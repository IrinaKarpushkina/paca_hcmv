#!/usr/bin/env python3
"""Step 19f - which kinds of regulatory element the virus spares, element by element.

Step 19 showed the gene-level result: where the viral genome contacts the chromosome, the
landscape-size penalty nearly vanishes. If that works through the elements themselves, the elements in
those bins should lose less H3K27ac and less accessibility. This script tests exactly that, separately
for distal elements with and without a TEAD1 peak and for promoters.

Coordinates. The elements are HS68/hg19, the viral contact is NHDF/hg38. An element is placed in hg38 by
its offset from its own gene's TSS: hg38 position = TSS(hg38) + (element midpoint - TSS(hg19)). Within a
few hundred kb of a gene that offset is constant, so for 100-kb bins this is as good as a liftover; it
does assume no rearrangement between the assemblies at that locus.

Usage: python 95_elements.py <label> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

LAB, OUT = sys.argv[1], pathlib.Path(sys.argv[2])
ROOT = pathlib.Path(__file__).resolve().parents[2]
HRES = 100_000
REP = open(OUT / f"report_elements_{LAB}.txt", "w", encoding="utf8")


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


E = pd.read_csv(ROOT / "vadim_step13_flexible_models/inputs/elements.tsv.gz", sep="\t")
G = pd.read_csv(ROOT / "vadim_step13_flexible_models/inputs/genes.tsv.gz", sep="\t")
H = pd.read_csv(ROOT / "step12_hic_polymer/results/hg38_genes_ens110.tsv.gz", sep="\t")
B = pd.read_csv(OUT / f"host_bins_viral_{LAB}.tsv.gz", sep="\t")
log(f"=== step 19f, elements, viral contact from {LAB} ===")

E[["e_chr", "e_rest"]] = E.element_id.str.split(":", expand=True)
E[["e_start", "e_end"]] = E.e_rest.str.split("-", expand=True).astype(int)
E["e_mid"] = (E.e_start + E.e_end) // 2

H["key"] = H["gid"].astype(str).str.replace(r"\.\d+$", "", regex=True)
G["key"] = G.gene_id.str.replace(r"\.\d+$", "", regex=True)
GG = G.merge(H[["key", "chr", "tss"]].rename(columns={"chr": "chrom", "tss": "tss38"}),
             on="key", how="inner")
log(f"genes with an hg38 TSS: {len(GG)} of {len(G)}")

D = E.merge(GG[["gene_id", "gene_tss", "chrom", "tss38", "logTPM", "dRNA", "n_all"]],
            on="gene_id", how="inner")
D["pos38"] = D.tss38 + (D.e_mid - D.gene_tss)
D["hbin"] = D.pos38 // HRES
D = D.merge(B[["chrom", "hbin", "viral_norm", "E1"]], on=["chrom", "hbin"], how="inner")
D["cls"] = np.where(D.TEAD1_peak == 1, "distal, TEAD1+", "distal, TEAD1-")
log(f"elements placed in a bin with a viral-contact value: {len(D)} of {len(E)}")

# promoters: one row per gene, at the gene's own bin
P = GG.copy()
P["hbin"] = P.tss38 // HRES
P = P.merge(B[["chrom", "hbin", "viral_norm", "E1"]], on=["chrom", "hbin"], how="inner")
log(f"promoters placed: {len(P)}")


def ols(d, y, cols, label):
    d = d[[y] + cols].replace([np.inf, -np.inf], np.nan).dropna()
    if len(d) < 200:
        log(f"   {label:26s} too few rows ({len(d)})")
        return None
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[cols].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {label:26s} n={len(d):6d}  viral={m.params['viral_norm']:+.3f} "
        f"[{ci.loc['viral_norm', 0]:+.3f}; {ci.loc['viral_norm', 1]:+.3f}] "
        f"p={m.pvalues['viral_norm']:.1e}")
    return m


log("\n1. what an element loses, against its contact with the virus")
log("   (covariates: its own mock strength, GC, CpG o/e, distance to the TSS, compartment E1)")
COV = ["viral_norm", "activity", "GC_full", "CpG_oe", "log_dist", "E1"]
for y, name in [("dK27", "Delta H3K27ac"), ("dATAC", "Delta ATAC"), ("dT", "Delta TEAD1")]:
    log(f"\n   {name}:")
    for c in ["distal, TEAD1+", "distal, TEAD1-"]:
        ols(D[D.cls == c], y, COV, c)
    log(f"      medians by tercile of viral contact:")
    d = D[[y, "viral_norm", "cls"]].dropna().copy()
    d["t"] = pd.qcut(d.viral_norm.rank(method="first"), 3, labels=["low", "mid", "high"])
    log("      " + d.groupby(["cls", "t"], observed=True)[y].median().unstack().round(3).to_string()
        .replace("\n", "\n      "))

log("\n2. promoters (the same gene's own bin)")
PCOV = ["viral_norm", "prom_K27", "prom_GC", "prom_CpG_oe", "logTPM", "E1"]
for y, name in [("dprom_K27", "Delta H3K27ac at the promoter"),
                ("dprom_ATAC", "Delta ATAC at the promoter"),
                ("dprom_TEAD1", "Delta TEAD1 at the promoter")]:
    ols(P, y, PCOV, name)

log("\n3. does the virus spare TEAD1-bound and TEAD1-free elements equally?")
for y in ["dK27", "dATAC"]:
    d = D[[y, "viral_norm", "activity", "GC_full", "CpG_oe", "log_dist", "E1", "TEAD1_peak"]].dropna().copy()
    d["z"] = (d.viral_norm - d.viral_norm.mean()) / d.viral_norm.std()
    d["ix"] = d.z * d.TEAD1_peak
    cols = ["z", "TEAD1_peak", "ix", "activity", "GC_full", "CpG_oe", "log_dist", "E1"]
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[cols].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {y}: viral x TEAD1-bound = {m.params['ix']:+.3f} "
        f"[{ci.loc['ix', 0]:+.3f}; {ci.loc['ix', 1]:+.3f}] p={m.pvalues['ix']:.1e}")

log("\n4. the gene-level penalty once the elements' own sparing is accounted for:")
agg = D.groupby("gene_id").agg(mean_viral=("viral_norm", "mean"), mean_dK27=("dK27", "mean"),
                               n_el=("dK27", "size")).reset_index()
Q = GG.merge(agg, on="gene_id", how="inner")
Q["ln1n"] = np.log1p(Q.n_all)
for cols, lab in [(["ln1n", "mean_viral", "logTPM"], "without element sparing"),
                  (["ln1n", "mean_viral", "mean_dK27", "logTPM"], "with mean Delta H3K27ac")]:
    d = Q[["dRNA"] + cols].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d.dRNA.astype(float), sm.add_constant(d[cols].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {lab:28s} n={len(d):5d}  ln(1+n)={m.params['ln1n']:+.3f} "
        f"[{ci.loc['ln1n', 0]:+.3f}; {ci.loc['ln1n', 1]:+.3f}]  "
        f"viral={m.params['mean_viral']:+.3f} "
        f"[{ci.loc['mean_viral', 0]:+.3f}; {ci.loc['mean_viral', 1]:+.3f}]")

D.to_csv(OUT / f"elements_viral_{LAB}.tsv.gz", sep="\t", index=False)
P.to_csv(OUT / f"promoters_viral_{LAB}.tsv.gz", sep="\t", index=False)
log("\ndone")
