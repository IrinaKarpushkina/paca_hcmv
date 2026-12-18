#!/usr/bin/env python3
"""Two self-checks on claims made in steps 19 and 22, both on tables already on disk.

1. Step 22 reads CTCF-rich landscapes as "architectural, not coactivator-driven". If that is right, the
   contact of CTCF-bound elements with their gene should survive infection better than that of other
   elements (dC), and their H3K27ac advantage should not be the whole story.
2. Step 7's penalty counts every distal element alike. Splitting n into near (<50 kb) and far elements
   asks whether the obligation is carried by one of them - step 14 found that order beyond 50 kb carries
   no information, which is not the same question.

Usage: python 121_checks.py <elements_factors.tsv.gz> <genes.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

EL, GEN, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
REP = open(OUT / "report_checks.txt", "w", encoding="utf8")
ECOV = ["activity", "GC_full", "CpG_oe", "log_dist"]
GCOV = ["prom_GC", "prom_CpG_oe", "logTPM", "log_len", "prom_ATAC", "prom_K27",
        "dT_dist", "dT_prom", "abc_TEAD1_share_HiChIP"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


E = pd.read_csv(EL, sep="\t")
G = pd.read_csv(GEN, sep="\t")
log("=== checks on steps 19 and 22 ===")

log("\n1. do CTCF-bound elements keep their contact with the gene better?")
for y, name in [("dC", "Delta contact (HiChIP)"), ("dK27", "Delta H3K27ac"),
                ("dATAC", "Delta ATAC")]:
    if y not in E.columns:
        log(f"   {y}: not in the table")
        continue
    d = E[[y, "CTCF", "TEAD1_peak"] + ECOV].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d[y].astype(float),
               sm.add_constant(d[["CTCF", "TEAD1_peak"] + ECOV].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {name:24s} n={len(d):6d} CTCF {m.params['CTCF']:+.3f} "
        f"[{ci.loc['CTCF', 0]:+.3f}; {ci.loc['CTCF', 1]:+.3f}] p={m.pvalues['CTCF']:.1e}")
log("   medians of Delta contact by CTCF status:")
if "dC" in E.columns:
    log("   " + E.groupby(E.CTCF == 1).dC.median().round(3).to_string().replace("\n", "\n   "))

log("\n2. is the penalty carried by near or by far elements?")
E["near"] = (E.log_dist < np.log10(50_000)).astype(int)      # log_dist is log10 of the distance
cnt = E.groupby("gene_id").near.agg(n_near="sum", n_tot="size").reset_index()
cnt["n_far"] = cnt.n_tot - cnt.n_near
Q = G.merge(cnt, on="gene_id", how="inner")
Q["ln_near"] = np.log1p(Q.n_near)
Q["ln_far"] = np.log1p(Q.n_far)
Q["ln1n"] = np.log1p(Q.n_all)
log(f"   genes: {len(Q)}; median near {Q.n_near.median():.0f}, median far {Q.n_far.median():.0f}")
for y in ["dRNA", "mle_TT_72h"]:
    if y not in Q.columns:
        continue
    d = Q[[y, "ln_near", "ln_far"] + GCOV].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d[y].astype(float),
               sm.add_constant(d[["ln_near", "ln_far"] + GCOV].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {y:14s} n={len(d):5d}  near {m.params['ln_near']:+.3f} "
        f"[{ci.loc['ln_near', 0]:+.3f}; {ci.loc['ln_near', 1]:+.3f}]   "
        f"far {m.params['ln_far']:+.3f} [{ci.loc['ln_far', 0]:+.3f}; {ci.loc['ln_far', 1]:+.3f}]")

log("\n3. number of elements at matched total activity (the sharpest form of 'obligation'):")
act = E.groupby("gene_id").agg(sum_act=("activity", "sum"), mean_act=("activity", "mean")).reset_index()
Q2 = Q.merge(act, on="gene_id", how="inner")
Q2["ln_sum_act"] = np.log1p(Q2.sum_act)
log(f"   Pearson(ln(1+n), ln(1+total activity)) = {Q2.ln1n.corr(Q2.ln_sum_act):.3f} "
    "- they are collinear by construction, so the joint model is read with care")
for y in ["dRNA", "mle_TT_72h"]:
    if y not in Q2.columns:
        continue
    for cols, lab in [(["ln1n"], "n alone"),
                      (["ln_sum_act"], "total activity alone"),
                      (["ln1n", "ln_sum_act"], "both together")]:
        d = Q2[[y] + cols + GCOV].replace([np.inf, -np.inf], np.nan).dropna()
        m = sm.OLS(d[y].astype(float),
                   sm.add_constant(d[cols + GCOV].astype(float))).fit(cov_type="HC3")
        ci = m.conf_int()
        parts = "  ".join(f"{c}={m.params[c]:+.3f} [{ci.loc[c, 0]:+.3f}; {ci.loc[c, 1]:+.3f}]"
                          for c in cols)
        log(f"   {y:14s} {lab:22s} n={len(d):5d}  {parts}")
log("\ndone")
