#!/usr/bin/env python3
"""Step 24, A2 of the plan. Number of elements at matched total activity, by matching.

The sharpest formulation the project has is this: at equal total activity, MORE elements is worse,
and at equal number of elements, more activity is better. It comes from a joint regression
(n -0.411, activity +0.183), and the two regressors are collinear at r = 0.90, which is exactly the
situation where a joint regression should not be trusted. So here it is done without regression:
pairs of genes matched on total activity (and on expression), differing in the number of elements.

If the sign survives matching, the sentence can go in the report. If it does not, it comes out.

Usage: python 161_matching.py <elements_factors.tsv.gz> <genes_factor_shares.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
from scipy import stats

EL, GEN, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_matching.txt", "w", encoding="utf8")
YS = ["dRNA", "mle_TT_72h", "mle_total_72h"]
ACT_TOL = 0.05          # max difference in ln(1+total activity) inside a pair
RATIO = 1.5             # the richer gene must have at least this many times more elements


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


E = pd.read_csv(EL, sep="\t")
G = pd.read_csv(GEN, sep="\t")
agg = E.groupby("gene_id").agg(sum_act=("activity", "sum"), n_el=("activity", "size")).reset_index()
D = G.merge(agg, on="gene_id", how="inner")
D["ln_act"] = np.log1p(D.sum_act)
D["ln_n"] = np.log1p(D.n_el)
log("=== step 24 / A2: number of elements at matched total activity, by matching ===")
log(f"genes: {len(D)}; Pearson(ln n, ln total activity) = {D.ln_n.corr(D.ln_act):+.3f} "
    "- this is why the joint regression needed replacing")

# strata: expression decile, so matched pairs are comparable in power as well
D["expr_d"] = pd.qcut(D.logTPM.rank(method="first"), 10, labels=False)


def match(df: pd.DataFrame, key: str, other: str, tol: float, ratio: float):
    """Pair each gene with the nearest gene of the same stratum on `other`, differing in `key`."""
    pairs = []
    for _, blk in df.groupby("expr_d"):
        b = blk.sort_values(other).reset_index(drop=True)
        vals = b[other].values
        used = np.zeros(len(b), bool)
        for i in range(len(b)):
            if used[i]:
                continue
            lo = np.searchsorted(vals, vals[i] - tol, "left")
            hi = np.searchsorted(vals, vals[i] + tol, "right")
            best, bestgap = -1, 0.0
            for j in range(lo, hi):
                if j == i or used[j]:
                    continue
                a, c = b[key].iloc[i], b[key].iloc[j]
                if min(a, c) <= 0:
                    continue
                gap = max(a, c) / min(a, c)
                if gap >= ratio and gap > bestgap:
                    best, bestgap = j, gap
            if best >= 0:
                used[i] = used[best] = True
                hi_i = i if b[key].iloc[i] > b[key].iloc[best] else best
                lo_i = best if hi_i == i else i
                pairs.append({"hi": b.gene_id.iloc[hi_i], "lo": b.gene_id.iloc[lo_i],
                              **{f"hi_{c}": b[c].iloc[hi_i] for c in [key, other] + YS
                                 if c in b.columns},
                              **{f"lo_{c}": b[c].iloc[lo_i] for c in [key, other] + YS
                                 if c in b.columns}})
    return pd.DataFrame(pairs)


log(f"\n1. matched on total activity (|d ln(1+act)| <= {ACT_TOL}) and expression decile,")
log(f"   differing in the number of elements by a factor of at least {RATIO}")
P = match(D, "n_el", "ln_act", ACT_TOL, RATIO)
log(f"   pairs formed: {len(P)}")
if len(P):
    log(f"   elements: richer {P.hi_n_el.median():.0f} vs poorer {P.lo_n_el.median():.0f} (median)")
    log(f"   total activity inside a pair differs by {np.abs(P.hi_ln_act - P.lo_ln_act).mean():.4f}"
        " on average (ln scale)")
    for y in YS:
        a, b = f"hi_{y}", f"lo_{y}"
        if a not in P.columns:
            continue
        s = P[[a, b]].replace([np.inf, -np.inf], np.nan).dropna()
        d = s[a] - s[b]
        w = stats.wilcoxon(s[a], s[b])
        ci = stats.bootstrap((d.values,), np.median, n_resamples=2000,
                             random_state=0).confidence_interval
        log(f"   {y:14s} pairs={len(s):5d}  median(more elements - fewer) = {d.median():+.3f} "
            f"[{ci.low:+.3f}; {ci.high:+.3f}]  Wilcoxon p={w.pvalue:.1e}  "
            f"share where more is worse: {(d < 0).mean() * 100:.0f}%")
    P.to_csv(OUT / "pairs_matched_activity.tsv.gz", sep="\t", index=False)

log(f"\n2. the mirror: matched on the NUMBER of elements, differing in total activity")
D["n_exact"] = D.n_el
Q = match(D, "sum_act", "ln_n", 1e-9, 1.5)     # same n (ln_n identical), activity differs >= 1.5x
log(f"   pairs formed: {len(Q)}")
if len(Q):
    for y in YS:
        a, b = f"hi_{y}", f"lo_{y}"
        if a not in Q.columns:
            continue
        s = Q[[a, b]].replace([np.inf, -np.inf], np.nan).dropna()
        d = s[a] - s[b]
        w = stats.wilcoxon(s[a], s[b])
        log(f"   {y:14s} pairs={len(s):5d}  median(more activity - less) = {d.median():+.3f}  "
            f"Wilcoxon p={w.pvalue:.1e}  share where more is better: {(d > 0).mean() * 100:.0f}%")
    Q.to_csv(OUT / "pairs_matched_number.tsv.gz", sep="\t", index=False)

log("\n3. how to read this")
log("   part 1 negative and part 2 positive -> the regression was telling the truth, and the")
log("   sentence 'at equal total activity, more elements is worse' can be written plainly.")
log("   either one at zero -> the joint regression was reading collinearity, and it comes out.")
log("\ndone")
