#!/usr/bin/env python3
"""Step 19c - is "viral contact" specific to the virus, or does it only mark bins that make many
trans contacts with anything?

A pseudo-virus is built from host chromosomes: for reference chromosomes REFS, the trans contacts of
every 100-kb bin with those chromosomes are summed and normalised exactly like the viral score. If the
response gradient and the weakening of the landscape-size penalty look the same for the pseudo-virus,
the gradient is about where a gene sits in the nucleus, not about the virus. The pseudo-virus is taken
from the mock file as well, where the virus is absent, which also tells whether infection is needed.

Usage: python 92_trans_control.py <hic file> <label> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import hicstraw
import statsmodels.api as sm

HIC, LAB, OUT = sys.argv[1], sys.argv[2], pathlib.Path(sys.argv[3])
ROOT = pathlib.Path(__file__).resolve().parents[2]
HRES = 100_000
REFS = ["chr2", "chr12", "chr18"]            # large, middling gene density
REP = open(OUT / f"report_trans_{LAB}.txt", "w", encoding="utf8")


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


h = hicstraw.HiCFile(HIC)
chroms = {c.name: c.length for c in h.getChromosomes()}
host = [c for c in chroms if c.startswith("chr")
        and c not in ("chrTB40E", "chrEBV", "chrM", "chrY")]
log(f"=== step 19c, {LAB} ===")
log(f"pseudo-virus = trans contacts with {', '.join(REFS)} at {HRES // 1000} kb")

rows = []
for ref in REFS:
    if ref not in chroms:
        continue
    for c in host:
        if c == ref:
            continue
        try:
            z = h.getMatrixZoomData(c, ref, "observed", "NONE", "BP", HRES)
            recs = z.getRecords(0, chroms[c], 0, chroms[ref])
        except Exception as exc:
            log(f"  {c}-{ref}: {exc}")
            continue
        if not recs:
            continue
        a = np.array([[r.binX, r.counts] for r in recs], dtype=float)
        rows.append(pd.DataFrame(dict(ref=ref, chrom=c,
                                      hbin=(a[:, 0] // HRES).astype(int), n=a[:, 1])))
T = pd.concat(rows).groupby(["ref", "chrom", "hbin"], as_index=False).n.sum()
log(f"trans contacts with the reference chromosomes: {T.n.sum():,.0f}")

# z-score within each reference, then average, so the three references weigh equally
T["z"] = T.groupby("ref").n.transform(lambda v: (np.log2(v + 1) - np.log2(v + 1).mean())
                                      / np.log2(v + 1).std())
P = T.groupby(["chrom", "hbin"], as_index=False).z.mean().rename(columns={"z": "pseudo"})

# normalise by cis coverage exactly as the viral score was
e1f = ROOT / f"step12_hic_polymer/results/hic/e1_100k_{LAB}.tsv.gz"
if e1f.exists():
    E1 = pd.read_csv(e1f, sep="\t")
    E1["hbin"] = E1.start // HRES
    P = P.merge(E1[["chr", "hbin", "E1", "cis_cov"]].rename(columns={"chr": "chrom"}),
                on=["chrom", "hbin"], how="left")
    P["pseudo_norm"] = P.pseudo - np.log2(P.cis_cov / P.cis_cov.median() + 0.01)
else:
    P["pseudo_norm"] = P.pseudo
P.to_csv(OUT / f"host_bins_pseudo_{LAB}.tsv.gz", sep="\t", index=False)

# join to the gene table of 90_viral.py (the viral score comes from the infected file)
src = "inf72_r1" if (OUT / "genes_viral_inf72_r1.tsv.gz").exists() else LAB
D = pd.read_csv(OUT / f"genes_viral_{src}.tsv.gz", sep="\t")
D = D.merge(P[["chrom", "hbin", "pseudo_norm"]], on=["chrom", "hbin"], how="left")
D = D[D.dRNA.notna() & D.pseudo_norm.notna() & D.viral_norm.notna()].copy()
D["ln1n"] = np.log1p(D.n_all)
log(f"\ngenes with both scores: {len(D)}; Spearman(viral, pseudo) = "
    f"{D.viral_norm.corr(D.pseudo_norm, method='spearman'):.3f}")


def ols(y, cols, d, label, show=2):
    d = d[[y] + cols].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d[y].astype(float),
               sm.add_constant(d[cols].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {label:34s} n={len(d):5d}  " + "  ".join(
        f"{c}={m.params[c]:+.3f} [{ci.loc[c, 0]:+.3f}; {ci.loc[c, 1]:+.3f}]" for c in cols[:show]))
    return m


log("\n1. response ~ each score, with the other one held fixed:")
ols("dRNA", ["viral_norm", "E1", "logTPM", "ln1n"], D, "viral only")
ols("dRNA", ["pseudo_norm", "E1", "logTPM", "ln1n"], D, "pseudo-virus only")
ols("dRNA", ["viral_norm", "pseudo_norm", "E1", "logTPM", "ln1n"], D, "both together")

log("\n2. landscape-size penalty inside terciles of each score:")
for sc in ["viral_norm", "pseudo_norm"]:
    D["t"] = pd.qcut(D[sc].rank(method="first"), 3, labels=["low", "mid", "high"])
    for t in ["low", "mid", "high"]:
        sub = D[D.t == t]
        ols("dRNA", ["ln1n", "E1", "logTPM"], sub, f"{sc} {t}", show=1)
        log(f"      median elements {sub.n_all.median():.0f}, "
            f"median logTPM {sub.logTPM.median():.2f}, median E1 {sub.E1.median():+.2f}")

log("\n3. interaction in one model (does the penalty really depend on the score?):")
for sc in ["viral_norm", "pseudo_norm"]:
    d = D[["dRNA", "ln1n", sc, "E1", "logTPM"]].dropna().copy()
    d["z"] = (d[sc] - d[sc].mean()) / d[sc].std()
    d["c_ln"] = d.ln1n - d.ln1n.mean()
    d["ix"] = d.c_ln * d.z
    m = sm.OLS(d.dRNA.astype(float),
               sm.add_constant(d[["c_ln", "z", "ix", "E1", "logTPM"]].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {sc:12s} ln(1+n) x score = {m.params['ix']:+.3f} "
        f"[{ci.loc['ix', 0]:+.3f}; {ci.loc['ix', 1]:+.3f}] p={m.pvalues['ix']:.1e}")

log("\n4. all interactions at once: viral contact is far more A-compartment-skewed than the\n"
    "   pseudo-virus, so the compartment and the expression level get their own interactions:")
d = D[["dRNA", "ln1n", "viral_norm", "pseudo_norm", "E1", "logTPM"]].dropna().copy()
for c in ["viral_norm", "pseudo_norm", "E1", "logTPM"]:
    d["z_" + c] = (d[c] - d[c].mean()) / d[c].std()
d["c_ln"] = d.ln1n - d.ln1n.mean()
ix = []
for c in ["viral_norm", "pseudo_norm", "E1", "logTPM"]:
    d["ix_" + c] = d.c_ln * d["z_" + c]
    ix.append("ix_" + c)
cols = ["c_ln"] + ["z_" + c for c in ["viral_norm", "pseudo_norm", "E1", "logTPM"]] + ix
m = sm.OLS(d.dRNA.astype(float), sm.add_constant(d[cols].astype(float))).fit(cov_type="HC3")
ci = m.conf_int()
log(f"   penalty at the mean of every score: {m.params['c_ln']:+.3f} "
    f"[{ci.loc['c_ln', 0]:+.3f}; {ci.loc['c_ln', 1]:+.3f}]")
for c in ix:
    log(f"   ln(1+n) x {c[3:]:12s} {m.params[c]:+.3f} [{ci.loc[c, 0]:+.3f}; {ci.loc[c, 1]:+.3f}] "
        f"p={m.pvalues[c]:.1e}")

D.to_csv(OUT / f"genes_pseudo_{LAB}.tsv.gz", sep="\t", index=False)
log("\ndone")
