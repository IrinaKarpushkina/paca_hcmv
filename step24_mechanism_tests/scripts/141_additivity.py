#!/usr/bin/env python3
"""Step 24, D1 of the plan. Are the two protections additive?

Step 21: a gene is protected if its promoter can start on its own (GABPA / NRF1 / YY1 bound).
Step 22: a gene is protected if its distal landscape is architectural (CTCF) rather than made of
coactivator-hungry enhancers.

Both were found separately, both act on top of TEAD1, and both were described as "independence from
the delivery of coactivators". That phrasing hides the question: are they two independent routes, or
one thing seen from two sides? If they are additive, the project's conclusion gains a second axis;
if one absorbs the other, the conclusion has to be stated as a single mechanism.

Usage: python 141_additivity.py <genes_motifs_chip.tsv.gz> <genes_factor_shares.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

MOT, SHR, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_additivity.txt", "w", encoding="utf8")
COV = ["prom_GC", "prom_CpG_oe", "logTPM", "log_len", "prom_ATAC", "prom_K27",
       "dT_dist", "dT_prom", "abc_TEAD1_share_HiChIP"]
YS = ["dRNA", "mle_TT_72h", "mle_total_72h"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


M = pd.read_csv(MOT, sep="\t")
S = pd.read_csv(SHR, sep="\t")
D = M.merge(S[["gene_id", "share_CTCF", "share_EP300", "share_YAP1"]], on="gene_id", how="inner")
log("=== step 24 / D1: are the promoter protection and the CTCF landscape additive? ===")
log(f"genes with both: {len(D)}")

# promoter protection: how many of GABPA and NRF1 are actually bound (step 21's dose axis)
D["prom_prot"] = D[["GABPA_chip", "NRF1_chip"]].sum(axis=1)
D["ln1n"] = np.log1p(D.n_all)
D["c_ln"] = D.ln1n - D.ln1n.mean()
D["c_prom"] = D.prom_prot - D.prom_prot.mean()
D["c_ctcf"] = D.share_CTCF - D.share_CTCF.mean()
D["i_prom"] = D.c_ln * D.c_prom
D["i_ctcf"] = D.c_ln * D.c_ctcf
D["i_3way"] = D.c_ln * D.c_prom * D.c_ctcf
log(f"promoter protection (0/1/2 of GABPA, NRF1 bound): "
    f"{D.prom_prot.value_counts().sort_index().to_dict()}")
log(f"share of CTCF elements: median {D.share_CTCF.median():.3f}, "
    f"Pearson with promoter protection {D.prom_prot.corr(D.share_CTCF):+.3f}")


def fit(y: str, xs: list[str]):
    d = D[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[xs].astype(float))).fit(cov_type="HC3")
    return m, m.conf_int(), len(d)


log("\n1. each interaction alone, then both together")
base = ["c_ln", "c_prom", "c_ctcf"] + COV
rows = []
for y in YS:
    if y not in D.columns:
        continue
    log(f"   {y}:")
    for xs, lab in [(["i_prom"] + base, "promoter alone"),
                    (["i_ctcf"] + base, "CTCF alone"),
                    (["i_prom", "i_ctcf"] + base, "both together")]:
        m, ci, n = fit(y, xs)
        parts = []
        for t, tl in [("i_prom", "promoter"), ("i_ctcf", "CTCF")]:
            if t in xs:
                parts.append(f"{tl} {m.params[t]:+.3f} [{ci.loc[t, 0]:+.3f}; {ci.loc[t, 1]:+.3f}]")
        log(f"      {lab:16s} n={n:5d}  " + "   ".join(parts))
        if lab == "both together":
            rows.append({"y": y, "prom": m.params["i_prom"], "ctcf": m.params["i_ctcf"], "n": n})

log("\n2. is a three-way term needed? (does one protection depend on the other?)")
for y in YS:
    if y not in D.columns:
        continue
    m, ci, n = fit(y, ["i_prom", "i_ctcf", "i_3way"] + base)
    log(f"   {y:14s} three-way {m.params['i_3way']:+.3f} "
        f"[{ci.loc['i_3way', 0]:+.3f}; {ci.loc['i_3way', 1]:+.3f}]  p={m.pvalues['i_3way']:.2f}")

log("\n3. is the CTCF interaction an artefact of genes with very few elements?")
log(f"   share_CTCF: zero for {(D.share_CTCF == 0).mean() * 100:.0f}% of genes; "
    f"among the rest, median {D.loc[D.share_CTCF > 0, 'share_CTCF'].median():.2f}")
log(f"   share = 1 (the whole landscape is CTCF) for {(D.share_CTCF == 1).sum()} genes, "
    f"of which {((D.share_CTCF == 1) & (D.n_all <= 2)).sum()} have at most 2 elements")
log("   the interaction restricted to genes with enough elements for the share to mean anything:")
for y in ["dRNA", "mle_TT_72h"]:
    if y not in D.columns:
        continue
    for lo in (1, 4, 8):
        s = D[D.n_all >= lo]
        d = s[[y, "i_prom", "i_ctcf"] + base].replace([np.inf, -np.inf], np.nan).dropna()
        m = sm.OLS(d[y].astype(float),
                   sm.add_constant(d[["i_prom", "i_ctcf"] + base].astype(float))).fit(cov_type="HC3")
        ci = m.conf_int()
        log(f"      {y:12s} n_all >= {lo}: n={len(d):5d}  "
            f"CTCF {m.params['i_ctcf']:+.3f} [{ci.loc['i_ctcf', 0]:+.3f}; {ci.loc['i_ctcf', 1]:+.3f}]"
            f"   promoter {m.params['i_prom']:+.3f} "
            f"[{ci.loc['i_prom', 0]:+.3f}; {ci.loc['i_prom', 1]:+.3f}]")

log("\n4. the penalty in the four corners (the readable form)")
log("   CTCF 'high' = the top fifth of the share among genes that have any CTCF element,")
log("   'low' = no CTCF element at all; genes in between are left out of this table.")
thr = D.loc[D.share_CTCF > 0, "share_CTCF"].quantile(0.8)
D["hi_ctcf"] = np.where(D.share_CTCF >= thr, 1, np.where(D.share_CTCF == 0, 0, -1))
D["hi_prom"] = (D.prom_prot >= 1).astype(int)
log(f"   threshold: share_CTCF >= {thr:.2f}")
for y in ["dRNA", "mle_TT_72h"]:
    if y not in D.columns:
        continue
    log(f"   {y}:")
    for hp in (0, 1):
        for hc in (0, 1):
            s = D[(D.hi_prom == hp) & (D.hi_ctcf == hc)]
            d = s[[y, "ln1n"] + COV].replace([np.inf, -np.inf], np.nan).dropna()
            if len(d) < 150:
                log(f"      promoter {hp}, CTCF {hc}: n={len(d)} - too few")
                continue
            m = sm.OLS(d[y].astype(float),
                       sm.add_constant(d[["ln1n"] + COV].astype(float))).fit(cov_type="HC3")
            ci = m.conf_int()
            log(f"      promoter {'yes' if hp else 'no ' }, CTCF {'high' if hc else 'low '}: "
                f"n={len(d):5d}  beta={m.params['ln1n']:+.3f} "
                f"[{ci.loc['ln1n', 0]:+.3f}; {ci.loc['ln1n', 1]:+.3f}]")

log("\n5. how to read this")
log("   both interactions keep their size when put together, and no three-way term is needed")
log("   -> two independent routes to protection, and the conclusion gains a second axis.")
log("   one absorbs the other -> a single mechanism described twice.")
log("\ndone")
