#!/usr/bin/env python3
"""Step 24, B1 of the plan. Is the contact preserved near the virus, or only the mark?

Step 19 found that near the viral genome distal elements keep H3K27ac (+0.126 / +0.101) while
promoters in the same 100-kb bins lose more (-0.051). Three readings compete:

  1. a local surplus of acetyltransferase around the replication compartments, with Pol II the
     thing promoters are short of;
  2. viral proteins acting as alternative factors on host enhancers;
  3. deacetylation simply blocked near the virus - the mark survives but the enhancer does not work.

Reading 3 is the one that would make the whole result decorative, and it is the one this script
settles: if the element's CONTACT with its gene survives near the virus as well as the mark does,
the element is still doing its job and reading 3 falls. There is a reason to expect this: four
fifths of the gene-level protection does not go through H3K27ac at all (the coefficient drops only
from +0.166 to +0.134 when mean dH3K27ac is added), so the mark cannot be the mechanism.

Usage: python 140_contact_vs_virus.py <elements_viral.tsv.gz> <promoters_viral.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

EL, PR, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_contact_vs_virus.txt", "w", encoding="utf8")
COV = ["activity", "GC_full", "CpG_oe", "log_dist", "E1"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


def fit(d: pd.DataFrame, y: str, xs: list[str]) -> tuple[float, float, float, float, int]:
    d = d[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[xs].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    return (m.params[xs[0]], ci.loc[xs[0], 0], ci.loc[xs[0], 1], m.pvalues[xs[0]], len(d))


E = pd.read_csv(EL, sep="\t")
log("=== step 24 / B1: does the contact survive near the virus, or only the mark? ===")
log(f"elements: {len(E)}; with a viral-contact value: {E.viral_norm.notna().sum()}")

# ---------------------------------------------------------------- 1. the three deltas, side by side
log("\n1. effect of viral contact on each delta of the element")
log("   (covariates: baseline activity, GC, CpG o/e, distance to TSS, compartment E1)")
log(f"   {'delta':10s} {'group':16s} {'beta':>8s} {'95% CI':>22s} {'p':>10s} {'n':>7s}")
rows = []
for y, ylab in [("dC", "contact"), ("dK27", "H3K27ac"), ("dATAC", "ATAC")]:
    if y not in E.columns:
        log(f"   {ylab}: not in the table")
        continue
    for lab, sub in [("all distal", E),
                     ("TEAD1+", E[E.TEAD1_peak == 1]),
                     ("TEAD1-", E[E.TEAD1_peak == 0])]:
        xs = ["viral_norm"] + COV + (["TEAD1_peak"] if lab == "all distal" else [])
        b, lo, hi, p, n = fit(sub, y, xs)
        log(f"   {ylab:10s} {lab:16s} {b:+8.3f} [{lo:+8.3f}; {hi:+8.3f}] {p:10.1e} {n:7d}")
        rows.append({"delta": ylab, "group": lab, "beta": b, "lo": lo, "hi": hi, "p": p, "n": n})
pd.DataFrame(rows).to_csv(OUT / "viral_effect_on_deltas.tsv", sep="\t", index=False,
                          float_format="%.4f")

# ------------------------------------------- 2. is the preserved contact independent of the mark?
log("\n2. is the contact preserved independently of the mark?")
log("   same model for the contact, but with dH3K27ac of the element added as a covariate:")
for lab, sub in [("all distal", E), ("TEAD1+", E[E.TEAD1_peak == 1]), ("TEAD1-", E[E.TEAD1_peak == 0])]:
    if "dC" not in E.columns or "dK27" not in E.columns:
        break
    b0, lo0, hi0, p0, n0 = fit(sub, "dC", ["viral_norm"] + COV)
    b1, lo1, hi1, p1, n1 = fit(sub, "dC", ["viral_norm", "dK27"] + COV)
    share = (1 - b1 / b0) * 100 if b0 else np.nan
    log(f"   {lab:12s} without dH3K27ac {b0:+.3f} [{lo0:+.3f}; {hi0:+.3f}]   "
        f"with it {b1:+.3f} [{lo1:+.3f}; {hi1:+.3f}]   explained by the mark: {share:.0f}%")

# ---------------------------------------------------------------- 3. medians by tercile
log("\n3. medians by tercile of viral contact (lower -> upper)")
q = E.viral_norm.quantile([1 / 3, 2 / 3]).values
E["vt"] = np.digitize(E.viral_norm, q)
for y, ylab in [("dC", "contact"), ("dK27", "H3K27ac"), ("dATAC", "ATAC")]:
    if y not in E.columns:
        continue
    for lab, sub in [("TEAD1+", E[E.TEAD1_peak == 1]), ("TEAD1-", E[E.TEAD1_peak == 0])]:
        med = sub.groupby("vt")[y].median()
        log(f"   {ylab:9s} {lab:8s} " + "  ".join(f"{v:+.3f}" for v in med.values))

# ---------------------------------------------------------------- 4. promoters, for the contrast
log("\n4. promoters in the same bins (the sign that cannot be a property of the territory)")
try:
    P = pd.read_csv(PR, sep="\t")
    log(f"   promoters: {len(P)}; columns with a delta: "
        f"{[c for c in P.columns if c.startswith('d')]}")
    pcov = [c for c in ["GC_full", "CpG_oe", "E1", "activity"] if c in P.columns]
    for y in ["dC", "dK27", "dATAC"]:
        if y in P.columns:
            b, lo, hi, p, n = fit(P, y, ["viral_norm"] + pcov)
            log(f"   {y:6s} {b:+8.3f} [{lo:+8.3f}; {hi:+8.3f}] p={p:.1e} n={n}")
except Exception as e:                                        # noqa: BLE001
    log(f"   promoter table unusable: {e}")

log("\n5. how to read this")
log("   contact clearly positive and little of it explained by the mark -> readings 1 and 2 stand,")
log("   reading 3 (the mark is decorative) falls: near the virus the element keeps working.")
log("   contact at zero while the mark is positive -> reading 3, and step 19's result 3 needs rewriting.")
log("\ndone")
