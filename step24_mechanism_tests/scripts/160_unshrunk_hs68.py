#!/usr/bin/env python3
"""Step 24, A1 of the plan. Redo the HS68 response ourselves, without shrinkage.

The project's headline number, beta at ln(1+n) = -0.225, is fitted on the authors' DESeq2 table
(eLife supp11), which was produced with `betaPrior = TRUE` and `lfcThreshold = 1`: the log2 fold
changes are shrunk. Shrinkage pulls weakly expressed genes towards zero, and the size of the distal
landscape is correlated with expression, so part of the slope could in principle be induced by it.

Here the response is rebuilt from the authors' own Salmon quantifications (GSE254735, four
libraries: UI rep1/2 and HCMV rep1/2) with no shrinkage at all, and the model of step 7 is refitted.

Two deviations from the authors' pipeline, both stated rather than hidden:
  * tximport is reimplemented as countsFromAbundance="lengthScaledTPM" (gene TPM summed, multiplied
    by the abundance-weighted gene length, rescaled to the library's read count). This is a
    documented tximport mode, not an invention, and it needs no per-gene offsets.
  * DESeq2 is pydeseq2, a port, not the R package - there is no R on this machine.
Both are checked against the authors' table by correlation before anything is concluded.

Usage: python 160_unshrunk_hs68.py <quant_dir> <gencode_v19.gtf.gz> <genes.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib, gzip, re
import numpy as np, pandas as pd
import statsmodels.api as sm

QD, GTF, GEN, OUT = (pathlib.Path(p) for p in sys.argv[1:5])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_unshrunk.txt", "w", encoding="utf8")
COV = ["dT_dist", "dT_prom", "logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27",
       "cls", "abc_TEAD1_share_HiChIP"]      # the exact model 2 of step 7
SAMPLES = {"GSM8056983": "UI_rep1", "GSM8056984": "UI_rep2",
           "GSM8056985": "HCMV_rep1", "GSM8056986": "HCMV_rep2"}


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


log("=== step 24 / A1: the HS68 response without shrinkage ===")

# --------------- tx2gene: UCSC's wgEncodeGencodeAttrsV19 (GENCODE v19, ids carry versions)
att = pd.read_csv(GTF, sep="\t", header=None, usecols=[0, 4],
                  names=["gene", "tx"], compression="infer")
t2g = dict(zip(att.tx.astype(str), att.gene.astype(str)))
log(f"transcripts in GENCODE v19: {len(t2g)}")

# ------------------------------------------------------- gene counts (lengthScaledTPM)
abu, lens, nreads = {}, {}, {}
for gsm, name in SAMPLES.items():
    f = next(QD.glob(f"{gsm}_*.quant.sf.gz"))
    q = pd.read_csv(f, sep="\t")
    q["gene"] = q.Name.map(t2g)
    q = q.dropna(subset=["gene"])
    g = q.groupby("gene")
    abu[name] = g.TPM.sum()
    # abundance-weighted effective length, as tximport does
    w = q.assign(x=q.TPM * q.EffectiveLength).groupby("gene").x.sum()
    lens[name] = (w / abu[name].replace(0, np.nan)).fillna(
        g.EffectiveLength.mean())
    nreads[name] = q.NumReads.sum()
    log(f"   {name}: {len(q)} transcripts mapped, {len(abu[name])} genes, "
        f"{nreads[name] / 1e6:.1f}M reads")

A = pd.DataFrame(abu)
L = pd.DataFrame(lens).reindex(A.index)
cnt = A * L                                        # TPM x length
cnt = cnt / cnt.sum() * pd.Series(nreads)          # rescale to the library's reads
cnt = cnt.round().astype(int)
log(f"gene x sample count matrix: {cnt.shape}")

keep = (cnt.sum(axis=1) >= 10) & cnt.index.str.startswith("ENSG")
cnt = cnt[keep]
log(f"after filtering (>=10 reads in total, human genes only): {cnt.shape}")

# ------------------------------------------------------------------ DESeq2, no shrinkage
from pydeseq2.dds import DeseqDataSet                                   # noqa: E402
from pydeseq2.ds import DeseqStats                                      # noqa: E402

meta = pd.DataFrame({"condition": ["UI", "UI", "HCMV", "HCMV"]},
                    index=list(SAMPLES.values()))
dds = DeseqDataSet(counts=cnt.T, metadata=meta, design="~condition", refit_cooks=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["condition", "HCMV", "UI"])
st.summary()
RES = st.results_df.copy()
RES.index = [i.split(".")[0] for i in RES.index]
RES = RES[~RES.index.duplicated()]
log(f"\nDESeq2 (pydeseq2, MLE, no shrinkage): {len(RES)} genes, "
    f"{(RES.padj < 0.05).sum()} with padj < 0.05")
RES.to_csv(OUT / "hs68_deseq2_unshrunk.tsv.gz", sep="\t")

# ------------------------------------------------------------------ compare and refit
G = pd.read_csv(GEN, sep="\t")
G["key"] = G.gene_id.astype(str).str.split(".").str[0]
G = G.merge(RES[["log2FoldChange", "baseMean", "padj"]].rename(
    columns={"log2FoldChange": "dRNA_mle"}), left_on="key", right_index=True, how="inner")
log(f"\ngenes matched to our table: {len(G)}")
ok = G[["dRNA", "dRNA_mle"]].replace([np.inf, -np.inf], np.nan).dropna()
log(f"   Pearson(authors' shrunk LFC, our MLE)  = {ok.dRNA.corr(ok.dRNA_mle):+.3f}")
log(f"   Spearman                                = "
    f"{ok.dRNA.corr(ok.dRNA_mle, method='spearman'):+.3f}")
log(f"   spread: SD shrunk {ok.dRNA.std():.3f} vs SD MLE {ok.dRNA_mle.std():.3f}"
    f"  (shrinkage narrows it, as expected)")
G["ln1n"] = np.log1p(G.n_all)
G.to_csv(OUT / "genes_with_mle.tsv.gz", sep="\t", index=False)


def fit(y: str, extra: list[str] | None = None) -> None:
    xs = ["ln1n"] + COV + (extra or [])
    d = G[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[xs].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {y:12s} n={len(d):5d}  beta ln(1+n) = {m.params['ln1n']:+.3f} "
        f"[{ci.loc['ln1n', 0]:+.3f}; {ci.loc['ln1n', 1]:+.3f}]  R2={m.rsquared:.3f}")


log("\n1. the penalty on both responses, same model 2 of step 7")
fit("dRNA")
fit("dRNA_mle")

log("\n2. restricted to well-measured genes, where shrinkage barely acts anyway")
for lo in (50, 200, 1000):
    s = G[G.baseMean >= lo]
    d = s[["dRNA_mle", "ln1n"] + COV].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d.dRNA_mle.astype(float),
               sm.add_constant(d[["ln1n"] + COV].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    d2 = s[["dRNA", "ln1n"] + COV].replace([np.inf, -np.inf], np.nan).dropna()
    m2 = sm.OLS(d2.dRNA.astype(float),
                sm.add_constant(d2[["ln1n"] + COV].astype(float))).fit(cov_type="HC3")
    log(f"   baseMean >= {lo:5d}: n={len(d):5d}   MLE {m.params['ln1n']:+.3f} "
        f"[{ci.loc['ln1n', 0]:+.3f}; {ci.loc['ln1n', 1]:+.3f}]   shrunk {m2.params['ln1n']:+.3f}")

log("\n3. is the slope driven by the weakly expressed genes that shrinkage touches most?")
G["expr_q"] = pd.qcut(G.baseMean.rank(method="first"), 4, labels=[1, 2, 3, 4])
for q in (1, 2, 3, 4):
    s = G[G.expr_q == q]
    d = s[["dRNA_mle", "ln1n"] + COV].replace([np.inf, -np.inf], np.nan).dropna()
    if len(d) < 200:
        continue
    m = sm.OLS(d.dRNA_mle.astype(float),
               sm.add_constant(d[["ln1n"] + COV].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   expression quartile {q}: n={len(d):5d}  MLE {m.params['ln1n']:+.3f} "
        f"[{ci.loc['ln1n', 0]:+.3f}; {ci.loc['ln1n', 1]:+.3f}]")

log("\ndone")
