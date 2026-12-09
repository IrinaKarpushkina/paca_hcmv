#!/usr/bin/env python3
"""Step 24, D3 of the plan. Is the viral-contact result a property of one Hi-C library?

Step 19 fitted the interaction ln(1+n) x viral contact on one infected map (72 h MOI5 Rep1). GEO
holds three more libraries that step 19 did not use: a true replicate at the same hour (HiC06),
a 96 h map (HiC15), and a second mock (HiC05). Here the same interaction is refitted on each, and
the viral-contact profiles are correlated between libraries. Two things are being asked:

  * is the contact map itself reproducible between replicates, and
  * does the biological interaction come out the same sign and size on each.

The mock libraries have no viral genome, so their "viral_norm" is whatever the pipeline produces
from an absent chromosome: they are the negative control, and the interaction there should be noise.

Usage: python 172_rep_consistency.py <step19_results> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

S19, OUT = (pathlib.Path(p) for p in sys.argv[1:3])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_replicates.txt", "w", encoding="utf8")
LIBS = {"inf72_r1": "72 h MOI5 Rep1 (used by step 19)",
        "inf72_r2": "72 h MOI5 Rep2 (new)",
        "inf96_r1": "96 h MOI5 Rep1 (new)",
        "inf96_r2": "96 h MOI5 Rep2",
        "mock72_r2": "72 h Mock Rep2 (new, negative control)"}
YS = ["dRNA", "mle_TT_72h", "mle_total_72h"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


log("=== step 24 / D3: the viral interaction on every Hi-C library ===")
tab = {}
for lib in LIBS:
    f = S19 / f"genes_viral_{lib}.tsv.gz"
    if not f.exists():
        log(f"   {lib}: no file, skipped")
        continue
    d = pd.read_csv(f, sep="\t")
    d["ln1n"] = np.log1p(d.n_all)
    tab[lib] = d
    nz = (d.viral_norm > 0).mean() * 100
    log(f"   {lib:10s} genes={len(d):6d}  viral_norm > 0 in {nz:5.1f}% of genes  "
        f"median {d.viral_norm.median():.4g}")

# ------------------------------------------------- 1. is the contact map itself reproducible?
log("\n1. correlation of the per-gene viral contact between libraries (Spearman)")
keys = list(tab)
M = pd.DataFrame(index=keys, columns=keys, dtype=float)
for a in keys:
    for b in keys:
        j = tab[a][["gene_id", "viral_norm"]].merge(
            tab[b][["gene_id", "viral_norm"]], on="gene_id", suffixes=("_a", "_b"))
        M.loc[a, b] = j.viral_norm_a.corr(j.viral_norm_b, method="spearman")
log(M.round(3).to_string())
M.to_csv(OUT / "viral_norm_correlations.tsv", sep="\t")

# ------------------------------------------------------- 2. the interaction on each library
log("\n2. the interaction ln(1+n) x viral contact, same model on each library")
log("   (viral contact standardised inside each library, so the coefficients are comparable)")
rows = []
for lib, d in tab.items():
    for y in YS:
        if y not in d.columns:
            continue
        s = d[[y, "ln1n", "viral_norm", "E1", "logTPM"]].replace(
            [np.inf, -np.inf], np.nan).dropna()
        if len(s) < 500 or s.viral_norm.std() == 0:
            log(f"   {lib:10s} {y:14s} not fittable: only {len(s)} genes survive, because this"
                " library has no viral chromosome at all, so the compartment column computed"
                " against it is empty. The mock's role is the correlation in part 1, not a model.")
            continue
        z = (s.viral_norm - s.viral_norm.mean()) / s.viral_norm.std()
        c = s.ln1n - s.ln1n.mean()
        X = pd.DataFrame({"c_ln": c, "z": z, "inter": c * z,
                          "E1": s.E1, "logTPM": s.logTPM})
        m = sm.OLS(s[y].astype(float), sm.add_constant(X)).fit(cov_type="HC3")
        ci = m.conf_int()
        rows.append({"library": lib, "response": y, "n": len(s),
                     "interaction": m.params["inter"], "lo": ci.loc["inter", 0],
                     "hi": ci.loc["inter", 1], "p": m.pvalues["inter"]})
        log(f"   {lib:10s} {y:14s} n={len(s):6d}  interaction {m.params['inter']:+.4f} "
            f"[{ci.loc['inter', 0]:+.4f}; {ci.loc['inter', 1]:+.4f}]  p={m.pvalues['inter']:.1e}")
R = pd.DataFrame(rows)
R.to_csv(OUT / "interaction_by_library.tsv", sep="\t", index=False)

log("\n3. infected against mock, per response")
for y in YS:
    s = R[R.response == y]
    inf = s[s.library.str.startswith("inf")]
    mk = s[s.library.str.startswith("mock")]
    if not len(inf):
        continue
    log(f"   {y:14s} infected: {', '.join(f'{v:+.4f}' for v in inf.interaction)}"
        f"   mean {inf.interaction.mean():+.4f}"
        + (f"   |   mock: {', '.join(f'{v:+.4f}' for v in mk.interaction)}" if len(mk) else ""))

log("\n4. how to read this")
log("   same sign and size on every infected library, and nothing in the mock -> step 19 is a")
log("   property of the infection, not of one library's depth or one day's experiment.")
log("\ndone")
