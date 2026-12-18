#!/usr/bin/env python3
"""Step 24, B1 diagnostic. The raw medians and the adjusted model disagree about the contact.

By tercile of viral contact the median dC rises (-0.508 -> -0.355), i.e. the contact looks better
near the virus. With covariates the coefficient is negative (-0.037). One of the covariates flips
the sign, and which one it is decides what the result means. This adds them one at a time.

Usage: python 140b_diagnose.py <elements_viral.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

EL, OUT = (pathlib.Path(p) for p in sys.argv[1:3])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_diagnose.txt", "w", encoding="utf8")
COV = ["activity", "GC_full", "CpG_oe", "log_dist", "E1"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


E = pd.read_csv(EL, sep="\t")
E = E[["dC", "dK27", "dATAC", "viral_norm", "TEAD1_peak"] + COV].replace(
    [np.inf, -np.inf], np.nan).dropna()
log("=== B1 diagnostic: why do the medians and the model disagree about dC? ===")
log(f"elements used: {len(E)}")


def beta(y: str, xs: list[str]) -> tuple[float, float, float]:
    m = sm.OLS(E[y].astype(float), sm.add_constant(E[xs].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    return m.params["viral_norm"], ci.loc["viral_norm", 0], ci.loc["viral_norm", 1]


log("\n1. covariates added one at a time, response dC")
b, lo, hi = beta("dC", ["viral_norm"])
log(f"   {'viral_norm alone':34s} {b:+.3f} [{lo:+.3f}; {hi:+.3f}]")
for c in COV:
    b, lo, hi = beta("dC", ["viral_norm", c])
    log(f"   + {c:32s} {b:+.3f} [{lo:+.3f}; {hi:+.3f}]")
b, lo, hi = beta("dC", ["viral_norm"] + COV)
log(f"   {'all together':34s} {b:+.3f} [{lo:+.3f}; {hi:+.3f}]")

log("\n2. the same for dH3K27ac, for comparison")
b, lo, hi = beta("dK27", ["viral_norm"])
log(f"   {'viral_norm alone':34s} {b:+.3f} [{lo:+.3f}; {hi:+.3f}]")
for c in COV:
    b, lo, hi = beta("dK27", ["viral_norm", c])
    log(f"   + {c:32s} {b:+.3f} [{lo:+.3f}; {hi:+.3f}]")
b, lo, hi = beta("dK27", ["viral_norm"] + COV)
log(f"   {'all together':34s} {b:+.3f} [{lo:+.3f}; {hi:+.3f}]")

log("\n3. what the covariates are correlated with (Spearman)")
for c in COV + ["dC", "dK27"]:
    log(f"   viral_norm vs {c:12s} {E.viral_norm.corr(E[c], method='spearman'):+.3f}"
        f"    dC vs {c:12s} {E.dC.corr(E[c], method='spearman'):+.3f}")

log("\n4. medians of dC by tercile of viral contact, within terciles of the flipping covariate")
q = E.viral_norm.quantile([1 / 3, 2 / 3]).values
E["vt"] = np.digitize(E.viral_norm, q)
for c in COV:
    if E[c].nunique() < 5:
        continue
    qq = E[c].quantile([1 / 3, 2 / 3]).values
    E["ct"] = np.digitize(E[c], qq)
    tab = E.pivot_table(index="ct", columns="vt", values="dC", aggfunc="median")
    log(f"   stratified by {c} (rows: its terciles; columns: viral terciles)")
    log("   " + tab.round(3).to_string().replace("\n", "\n   "))

log("\n5. the same stratification for dH3K27ac, to see whether it behaves differently")
qq = E.activity.quantile([1 / 3, 2 / 3]).values
E["ct"] = np.digitize(E.activity, qq)
for y in ["dK27", "dC"]:
    tab = E.pivot_table(index="ct", columns="vt", values=y, aggfunc="median")
    log(f"   {y} by activity tercile (rows) x viral tercile (columns)")
    log("   " + tab.round(3).to_string().replace("\n", "\n   "))

log("\ndone")
