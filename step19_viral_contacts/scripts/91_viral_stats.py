#!/usr/bin/env python3
"""Step 19b - two questions the raw counts of 90_viral.py cannot answer by themselves.

1. Do different parts of the viral genome land on different parts of the host genome?
   The between-window correlation of host profiles is meaningless without a ceiling, so the same
   window is split in half (binomial thinning) and correlated with itself: that is the ceiling
   set by counting noise. Between-window correlation is compared with it.
2. Is "genes near viral DNA fall less" more than the compartment? Regression of the response on
   viral contact with the compartment (E1), expression and landscape size as covariates, and the
   resistant/vulnerable contrast of step 17 adjusted the same way.

Usage: python 91_viral_stats.py <label> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

LAB, OUT = sys.argv[1], pathlib.Path(sys.argv[2])
REP = open(OUT / f"report_viral_stats_{LAB}.txt", "w", encoding="utf8")
rng = np.random.default_rng(0)


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


M = pd.read_csv(OUT / f"viral_host_matrix_{LAB}.tsv.gz", sep="\t")
cols = [c for c in M.columns if c not in ("chrom", "hbin")]
X = M[cols].to_numpy(float)
log(f"=== step 19b, {LAB} ===")
log(f"host bins: {X.shape[0]}, viral windows: {X.shape[1]}, contacts: {X.sum():,.0f}")

# --- 1. ceiling from counting noise: split each window's counts in two halves
half_r = []
for j in range(X.shape[1]):
    a = rng.binomial(X[:, j].astype(int), 0.5)
    b = X[:, j] - a
    if a.sum() < 100:
        continue
    half_r.append(pd.Series(a).corr(pd.Series(b), method="spearman"))
P = X / X.sum(0, keepdims=True)
C = pd.DataFrame(P, columns=cols).corr(method="spearman").to_numpy()
iu = np.triu_indices_from(C, 1)
log(f"\n1. host profiles of viral 10-kb windows")
log(f"   within-window split-half (ceiling set by counting noise): median {np.median(half_r):.3f} "
    f"[{np.min(half_r):.3f}; {np.max(half_r):.3f}]")
log(f"   between windows: median {np.median(C[iu]):.3f} [{C[iu].min():.3f}; {C[iu].max():.3f}]")
# a half carries half the counts, so the split-half value understates the full-depth ceiling:
# Spearman-Brown puts it on the same footing as the between-window value
hm = float(np.median(half_r))
ceil = 2 * hm / (1 + hm)
btw = float(np.median(C[iu]))
log(f"   ceiling at full depth (Spearman-Brown of the split-half): {ceil:.3f}")
log(f"   between windows / ceiling = {btw / ceil:.2f}  "
    f"({'indistinguishable: the viral genome acts as one object' if btw / ceil > 0.9 else 'windows differ beyond counting noise'})")

# --- 2. host side
f = OUT / f"genes_viral_{LAB}.tsv.gz"
if not f.exists():
    log("no gene table; stop")
    raise SystemExit
D = pd.read_csv(f, sep="\t")
D = D[D.viral_norm.notna() & D.dRNA.notna()].copy()
D["ln1n"] = np.log1p(D.n_all)
log(f"\n2. genes: {len(D)} (with compartment E1: {D.E1.notna().sum()})")


def ols(y, cols, d, label):
    d = d[[y] + cols].replace([np.inf, -np.inf], np.nan).dropna()
    X = sm.add_constant(d[cols].astype(float))
    m = sm.OLS(d[y].astype(float), X).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {label:38s} n={len(d):5d}  " + "  ".join(
        f"{c}={m.params[c]:+.3f} [{ci.loc[c, 0]:+.3f}; {ci.loc[c, 1]:+.3f}]" for c in cols[:2]))
    return m


log("\n   response ~ viral contact (+ covariates), HS68 dRNA:")
ols("dRNA", ["viral_norm"], D, "viral only")
ols("dRNA", ["viral_norm", "E1"], D, "+ compartment E1")
ols("dRNA", ["viral_norm", "E1", "logTPM", "ln1n"], D, "+ expression and landscape size")

log("\n   does viral contact explain the resistant/vulnerable split of step 17?")
for q in ["Q1", "Q4"]:
    sub = D[(D.size_q == q) & D.grp.isin(["resistant", "vulnerable"])].copy()
    sub["res"] = (sub.grp == "resistant").astype(float)
    m = sm.OLS(sub["viral_norm"].astype(float),
               sm.add_constant(sub[["res", "E1", "logTPM"]].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {q}: viral contact, resistant - vulnerable (adjusted for E1 and expression) "
        f"{m.params['res']:+.3f} [{ci.loc['res', 0]:+.3f}; {ci.loc['res', 1]:+.3f}] p={m.pvalues['res']:.3f}")

log("\n   size penalty inside terciles of viral contact (model 2, HS68):")
D["vt"] = pd.qcut(D.viral_norm.rank(method="first"), 3, labels=["low", "mid", "high"])
for t in ["low", "mid", "high"]:
    sub = D[D.vt == t]
    m = ols("dRNA", ["ln1n", "E1", "logTPM"], sub, f"viral contact {t}")
log("\ndone")
