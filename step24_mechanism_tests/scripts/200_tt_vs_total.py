#!/usr/bin/env python3
"""Step 24, D4 of the plan. Synthesis or stability: resolving a sign we never resolved.

NHDF gives paired measurements on the same libraries: TT-seq, which labels one hour of new RNA, and
total RNA, which is the standing pool. The difference D = TT - total says where the landscape
penalty acts. Synthesis only -> D near zero. Partly in RNA stability -> D away from zero.

The project has two answers that disagree. Comparing the landscape GROUPS gave D = +0.11; the
continuous model on ln(1+n) gave -0.05. One of them is wrong, or they are measuring different
things, and the report cannot carry both.

Four ways of asking, from the weakest assumption to the strongest:
  1. the two slopes side by side, with a paired bootstrap over genes for the DIFFERENCE of slopes -
     this is the statistic the question actually needs, and the project never computed it,
  2. the group contrasts, recomputed on every grouping column the table carries,
  3. the shape: D by decile of ln(1+n), because a group contrast compares the ends while a slope
     averages the middle - a non-monotone relation makes both answers true and both misleading,
  4. matched pairs, as A2 did, which assumes no functional form at all.

Usage: python 200_tt_vs_total.py <promoters.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats

PRO, OUT = (pathlib.Path(p) for p in sys.argv[1:3])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_tt_vs_total.txt", "w", encoding="utf8")
COV = ["logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27", "dT_dist", "dT_prom",
       "cls", "abc_TEAD1_share_HiChIP"]
rng = np.random.default_rng(0)


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


P = pd.read_csv(PRO, sep="\t")
P["ln1n"] = np.log1p(P.n_all)
for h in ("72h", "96h"):
    a, b = f"mle_TT_{h}", f"mle_total_{h}"
    if a in P.columns and b in P.columns:
        P[f"D_{h}"] = P[a] - P[b]
log("=== step 24 / D4: synthesis or stability, and why the two answers differed ===")
log(f"genes: {len(P)}")
for h in ("72h", "96h"):
    if f"D_{h}" in P.columns:
        s = P[f"D_{h}"].dropna()
        log(f"   D_{h} = TT - total: median {s.median():+.3f}, mean {s.mean():+.3f}, "
            f"SD {s.std():.3f}, n {len(s)}")
        log(f"      Pearson(TT, total) = "
            f"{P[f'mle_TT_{h}'].corr(P[f'mle_total_{h}']):+.3f}")


def slope(d: pd.DataFrame, y: str, idx=None) -> float:
    s = d if idx is None else d.iloc[idx]
    X = sm.add_constant(s[["ln1n"] + COV].astype(float))
    b, *_ = np.linalg.lstsq(X.values, s[y].astype(float).values, rcond=None)
    return float(b[1])


log("\n1. the two slopes, and a paired bootstrap for their difference")
log("   the same genes enter both slopes, so the bootstrap resamples GENES, not fits")
for h in ("72h", "96h"):
    ya, yb, yd = f"mle_TT_{h}", f"mle_total_{h}", f"D_{h}"
    if yd not in P.columns:
        continue
    d = P[[ya, yb, yd, "ln1n"] + COV].replace([np.inf, -np.inf], np.nan).dropna()
    sa, sb = slope(d, ya), slope(d, yb)
    md = sm.OLS(d[yd].astype(float),
                sm.add_constant(d[["ln1n"] + COV].astype(float))).fit(cov_type="HC3")
    boot = np.empty(2000)
    n = len(d)
    for i in range(2000):
        idx = rng.integers(0, n, n)
        boot[i] = slope(d, ya, idx) - slope(d, yb, idx)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    ci = md.conf_int()
    log(f"   {h}: n={n}")
    log(f"      slope on TT-seq (nascent)      {sa:+.4f}")
    log(f"      slope on total RNA             {sb:+.4f}")
    log(f"      difference TT - total          {sa - sb:+.4f}  bootstrap 95% [{lo:+.4f}; {hi:+.4f}]"
        f"{'  (excludes 0)' if lo * hi > 0 else '  (includes 0)'}")
    log(f"      the same from the model on D   {md.params['ln1n']:+.4f} "
        f"[{ci.loc['ln1n', 0]:+.4f}; {ci.loc['ln1n', 1]:+.4f}]  p={md.pvalues['ln1n']:.1e}")

log("\n2. the group contrasts, on every grouping column the table carries")
for col in ["group_H2", "h1_set", "manyAlt", "T", "alt", "cls"]:
    if col not in P.columns or P[col].nunique() > 8 or P[col].nunique() < 2:
        continue
    for h in ("72h", "96h"):
        if f"D_{h}" not in P.columns:
            continue
        g = P.groupby(col)[f"D_{h}"].agg(["median", "mean", "size"])
        parts = "  ".join(f"{k}: {v['median']:+.3f} (n={int(v['size'])})"
                          for k, v in g.iterrows())
        lv = list(g.index)
        contrast = g.loc[lv[-1], "median"] - g.loc[lv[0], "median"]
        log(f"   {col:9s} D_{h}:  {parts}   |  {lv[-1]} - {lv[0]} = {contrast:+.3f}")

log("\n3. the shape: D by decile of ln(1+n)")
log("   a group contrast reads the ends; a slope averages. If this is non-monotone, both the")
log("   +0.11 and the -0.05 are arithmetically right and both are the wrong summary.")
for h in ("72h", "96h"):
    if f"D_{h}" not in P.columns:
        continue
    d = P[[f"D_{h}", "n_all", "ln1n"]].dropna()
    d["dec"] = pd.qcut(d.ln1n.rank(method="first"), 10, labels=False)
    g = d.groupby("dec").agg(n_el=("n_all", "median"), D=(f"D_{h}", "median"),
                             n=(f"D_{h}", "size"))
    log(f"   {h}: " + "  ".join(f"[{int(r.n_el)}el {r.D:+.3f}]" for _, r in g.iterrows()))
    rho = stats.spearmanr(d.ln1n, d[f"D_{h}"])
    log(f"      Spearman(ln(1+n), D) = {rho.statistic:+.3f}  p={rho.pvalue:.1e}  (no covariates)")

log("\n4. matched pairs: same expression decile, number of elements differing at least 2x")
P["expr_d"] = pd.qcut(P.logTPM.rank(method="first"), 10, labels=False)
for h in ("72h", "96h"):
    if f"D_{h}" not in P.columns:
        continue
    pairs = []
    for _, blk in P.dropna(subset=[f"D_{h}"]).groupby("expr_d"):
        b = blk.sort_values("logTPM").reset_index(drop=True)
        used = np.zeros(len(b), bool)
        for i in range(len(b)):
            if used[i]:
                continue
            for j in range(i + 1, min(len(b), i + 25)):
                if used[j] or abs(b.logTPM.iloc[i] - b.logTPM.iloc[j]) > 0.05:
                    continue
                a, c = b.n_all.iloc[i], b.n_all.iloc[j]
                if min(a, c) <= 0 or max(a, c) / min(a, c) < 2:
                    continue
                used[i] = used[j] = True
                hi_i, lo_i = (i, j) if a > c else (j, i)
                pairs.append({"hi_D": b[f"D_{h}"].iloc[hi_i], "lo_D": b[f"D_{h}"].iloc[lo_i],
                              "hi_n": b.n_all.iloc[hi_i], "lo_n": b.n_all.iloc[lo_i]})
                break
    Q = pd.DataFrame(pairs)
    if len(Q) < 50:
        log(f"   {h}: only {len(Q)} pairs, not enough")
        continue
    dd = Q.hi_D - Q.lo_D
    w = stats.wilcoxon(Q.hi_D, Q.lo_D)
    log(f"   {h}: pairs={len(Q)}  elements {Q.hi_n.median():.0f} vs {Q.lo_n.median():.0f}  "
        f"median(D rich - D poor) = {dd.median():+.3f}  Wilcoxon p={w.pvalue:.1e}")

log("\n5. how to read this")
log("   difference of slopes with a CI that includes 0 -> the penalty is on synthesis, and the")
log("   +0.11 group contrast was reading the groups' edges, not a stability effect. That sentence")
log("   then comes out of the report.")
log("   CI away from 0 and the matched pairs agreeing -> there is a real stability component, and")
log("   it should be stated with the slope difference, not the group contrast.")
log("\ndone")
