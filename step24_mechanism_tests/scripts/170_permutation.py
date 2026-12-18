#!/usr/bin/env python3
"""Step 24, D2 of the plan. A permutation null for step 19 inside compartment deciles.

The pseudo-virus control asks whether any trans-contacting region would do. This asks something
stricter: inside deciles of E1, where the chromatin environment is held nearly constant, is the
observed interaction larger than what shuffling the viral contact between comparable bins produces?
The null preserves the compartment structure exactly and destroys only which bin the virus is near.

Usage: python 170_permutation.py <step19_results> <out_dir> [n_permutations]
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

S19, OUT = (pathlib.Path(p) for p in sys.argv[1:3])
NPERM = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_permutation.txt", "w", encoding="utf8")
rng = np.random.default_rng(0)


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


G = pd.read_csv(S19 / "genes_viral_inf72_r1.tsv.gz", sep="\t")
G["ln1n"] = np.log1p(G.n_all)
log("=== step 24 / D2: permutation null inside compartment deciles ===")
log(f"genes: {len(G)}; permutations: {NPERM}")


def interaction(d: pd.DataFrame, y: str, v: np.ndarray) -> float:
    z = (v - v.mean()) / v.std()
    c_ln = d.ln1n.values - d.ln1n.values.mean()
    X = np.column_stack([np.ones(len(d)), c_ln, z, c_ln * z,
                         d.E1.values, d.logTPM.values])
    b, *_ = np.linalg.lstsq(X, d[y].values, rcond=None)
    return float(b[3])


for y in ["dRNA", "mle_TT_72h"]:
    if y not in G.columns:
        continue
    d = G[[y, "ln1n", "viral_norm", "E1", "logTPM"]].replace(
        [np.inf, -np.inf], np.nan).dropna().reset_index(drop=True)
    obs = interaction(d, y, d.viral_norm.values)
    # shuffle the viral contact only between genes in the same E1 decile
    dec = pd.qcut(d.E1.rank(method="first"), 10, labels=False).values
    null = np.empty(NPERM)
    for i in range(NPERM):
        v = d.viral_norm.values.copy()
        for k in range(10):
            idx = np.flatnonzero(dec == k)
            v[idx] = rng.permutation(v[idx])
        null[i] = interaction(d, y, v)
    p = (np.sum(np.abs(null) >= abs(obs)) + 1) / (NPERM + 1)
    z = (obs - null.mean()) / null.std()
    log(f"\n   {y}: n={len(d)}")
    log(f"      observed interaction      {obs:+.4f}")
    log(f"      null mean / SD            {null.mean():+.4f} / {null.std():.4f}")
    log(f"      null 2.5% / 97.5%         {np.percentile(null, 2.5):+.4f} / "
        f"{np.percentile(null, 97.5):+.4f}")
    log(f"      z against the null        {z:+.1f}")
    log(f"      two-sided empirical p     {p:.4f}"
        f"{'  (no permutation reached the observed value)' if p <= 1 / (NPERM + 1) else ''}")
    pd.DataFrame({"null": null}).to_csv(OUT / f"perm_null_{y}.tsv.gz", sep="\t", index=False)

log("\ndone")
