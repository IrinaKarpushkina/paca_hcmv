#!/usr/bin/env python3
"""Step 24, A3 of the plan. One big element or many small ones, at matched total activity.

A2 showed by matching that at equal total activity more elements is worse. This asks the same
question in the form the enhancer field already uses: stitch elements that lie within 12.5 kb of
each other into single units (the super-enhancer convention), then compare genes whose landscape is
one large unit with genes whose landscape is scattered across many units - at the same total
activity. If the obligation is carried by the NUMBER of independent units, the scattered gene
should lose more.

This is an independent form of the same test: the stitching changes what counts as "one element",
so a result that survives it is not an artefact of how peaks were called.

Usage: python 162_stitching.py <elements_factors.tsv.gz> <genes_factor_shares.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats

EL, GEN, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_stitching.txt", "w", encoding="utf8")
STITCH = 12_500
YS = ["dRNA", "mle_TT_72h", "mle_total_72h"]
COV = ["logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27", "dT_dist", "dT_prom",
       "cls", "abc_TEAD1_share_HiChIP"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


E = pd.read_csv(EL, sep="\t")
G = pd.read_csv(GEN, sep="\t")
log("=== step 24 / A3: one big unit or many small ones, at matched total activity ===")
cols = {c.lower(): c for c in E.columns}
chrom = cols.get("e_chr") or cols.get("chrom")
start, end = cols.get("e_start"), cols.get("e_end")
if not (chrom and start and end):
    log(f"element coordinates not in the table; columns are: {list(E.columns)}")
    sys.exit(1)

# ------------------------------------------------------------------ stitching
E = E.sort_values([chrom, start]).reset_index(drop=True)
new_chr = E[chrom].ne(E[chrom].shift())
gap = E[start] - E[end].shift()
E["unit"] = (new_chr | (gap > STITCH)).cumsum()
log(f"elements: {len(E)} -> stitched units: {E.unit.nunique()} (gap <= {STITCH // 1000} kb)")

per = E.groupby(["gene_id", "unit"]).agg(u_act=("activity", "sum"),
                                         u_n=("activity", "size")).reset_index()
agg = per.groupby("gene_id").agg(n_units=("unit", "size"), sum_act=("u_act", "sum"),
                                 max_unit=("u_act", "max")).reset_index()
agg["top_share"] = agg.max_unit / agg.sum_act.replace(0, np.nan)
D = G.merge(agg, on="gene_id", how="inner")
D["ln_units"] = np.log1p(D.n_units)
D["ln_act"] = np.log1p(D.sum_act)
D["ln1n"] = np.log1p(D.n_all)
log(f"genes: {len(D)}; units per gene: median {D.n_units.median():.0f}, "
    f"max {D.n_units.max():.0f}")
log(f"share of the landscape in its biggest unit: median {D.top_share.median():.2f}")

# ------------------------------------------------- 1. units vs elements in one model
log("\n1. does the penalty follow the number of UNITS as well as the number of elements?")
for y in YS:
    if y not in D.columns:
        continue
    for xs, lab in [(["ln1n"], "elements only"), (["ln_units"], "units only"),
                    (["ln1n", "ln_units"], "both")]:
        d = D[[y] + xs + COV].replace([np.inf, -np.inf], np.nan).dropna()
        m = sm.OLS(d[y].astype(float),
                   sm.add_constant(d[xs + COV].astype(float))).fit(cov_type="HC3")
        ci = m.conf_int()
        parts = "  ".join(f"{c}={m.params[c]:+.3f} [{ci.loc[c, 0]:+.3f}; {ci.loc[c, 1]:+.3f}]"
                          for c in xs)
        log(f"   {y:14s} {lab:14s} n={len(d):5d}  {parts}")

# ------------------------------------------- 2. concentrated vs scattered, matched on activity
log("\n2. concentrated against scattered, matched on total activity and expression decile")
log("   concentrated = the biggest unit holds most of the landscape's activity (top tercile of")
log("   top_share); scattered = bottom tercile. Pairs are matched within expression deciles.")
D["expr_d"] = pd.qcut(D.logTPM.rank(method="first"), 10, labels=False)
q = D.top_share.quantile([1 / 3, 2 / 3]).values
D["conc"] = np.digitize(D.top_share, q)
log(f"   top_share thresholds: {q[0]:.2f}, {q[1]:.2f}; "
    f"group sizes {D.conc.value_counts().sort_index().to_dict()}")

pairs = []
for _, blk in D.groupby("expr_d"):
    a = blk[blk.conc == 2].sort_values("ln_act").reset_index(drop=True)   # concentrated
    b = blk[blk.conc == 0].sort_values("ln_act").reset_index(drop=True)   # scattered
    if not len(a) or not len(b):
        continue
    used = np.zeros(len(b), bool)
    vals = b.ln_act.values
    for i in range(len(a)):
        j = int(np.searchsorted(vals, a.ln_act.iloc[i]))
        best = -1
        for k in range(max(0, j - 12), min(len(b), j + 12)):
            if used[k] or abs(vals[k] - a.ln_act.iloc[i]) > 0.05:
                continue
            best = k
            break
        if best >= 0:
            used[best] = True
            pairs.append({"conc_gene": a.gene_id.iloc[i], "scat_gene": b.gene_id.iloc[best],
                          "conc_units": a.n_units.iloc[i], "scat_units": b.n_units.iloc[best],
                          **{f"conc_{y}": a[y].iloc[i] for y in YS if y in a.columns},
                          **{f"scat_{y}": b[y].iloc[best] for y in YS if y in b.columns}})
P = pd.DataFrame(pairs)
log(f"   pairs formed: {len(P)}")
if len(P):
    log(f"   units: concentrated {P.conc_units.median():.0f} vs scattered "
        f"{P.scat_units.median():.0f} (median)")
    for y in YS:
        a, b = f"conc_{y}", f"scat_{y}"
        if a not in P.columns:
            continue
        s = P[[a, b]].replace([np.inf, -np.inf], np.nan).dropna()
        d = s[a] - s[b]
        w = stats.wilcoxon(s[a], s[b])
        log(f"   {y:14s} pairs={len(s):5d}  median(concentrated - scattered) = {d.median():+.3f}"
            f"  Wilcoxon p={w.pvalue:.1e}  share where concentrated is better: "
            f"{(d > 0).mean() * 100:.0f}%")
    P.to_csv(OUT / "pairs_concentrated_scattered.tsv.gz", sep="\t", index=False)

log("\n3. how to read this")
log("   concentrated better than scattered at equal total activity -> the obligation is carried")
log("   by the number of independent units, and A2 is not an artefact of peak calling.")
log("\ndone")
