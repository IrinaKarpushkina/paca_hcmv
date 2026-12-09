#!/usr/bin/env python3
"""Step 24: the report's own registered prediction, tested.

Section 7 of the report, written before any of this, states the prediction plainly: if the viral
replication compartments hold an excess of p300/CBP while free Pol II runs short, then "Pol II ChIP
or PRO-seq should show Pol II FALLING at promoters near the virus while H3K27ac is preserved on the
neighbouring enhancers", and it names GSE113394 as the dataset that can test it.

The data are now extracted, so the prediction is tested rather than left standing. The same
technical null runs alongside: two uninfected libraries, where nothing biological can be true.

Usage: python 182_promoter_prediction.py <proseq_genes.tsv.gz> <proseq_elements.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

G, E, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_prediction.txt", "w", encoding="utf8")
PAIRS = [("Towne_96h", "96 h, primary"), ("TB40E_4h", "4 h"), ("mockVmock", "TECHNICAL NULL")]
GCOV = ["logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27", "E1"]
ECOV = ["activity", "GC_full", "CpG_oe", "log_dist", "E1"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


def fit(d, y, xs, label, key):
    s = d[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    if len(s) < 300:
        log(f"   {label:52s} too few rows ({len(s)})")
        return
    m = sm.OLS(s[y].astype(float), sm.add_constant(s[xs].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {label:52s} n={len(s):6d}  {key}={m.params[key]:+.4f} "
        f"[{ci.loc[key, 0]:+.4f}; {ci.loc[key, 1]:+.4f}]  p={m.pvalues[key]:.1e}")


g = pd.read_csv(G, sep="\t")
e = pd.read_csv(E, sep="\t")
g["c_v"] = g.viral_norm - g.viral_norm.mean()
e["c_v"] = e.viral_norm - e.viral_norm.mean()
log("=== step 24: testing the report's own prediction about Pol II near the virus ===")
log("prediction: polymerase FALLS at promoters near the virus, while the neighbouring distal")
log("elements keep their mark. A negative coefficient below is the prediction coming true.")

log("\n1. promoters: polymerase against the gene's contact with the virus")
for nm, note in PAIRS:
    for pref, what in (("dpause", "loaded at the promoter"), ("dbody", "elongating")):
        col = f"{pref}_{nm}"
        if col not in g.columns:
            continue
        fit(g, col, ["c_v"] + GCOV, f"{note:14s} {what:22s}", "c_v")

log("\n2. the same elements, for the comparison the prediction is about")
for nm, note in PAIRS:
    col = f"del_{nm}"
    if col in e.columns:
        fit(e, col, ["c_v"] + ECOV, f"{note:14s} polymerase on distal elements", "c_v")

log("\n3. verdict")
log("   promoters negative and elements positive -> the prediction holds as written.")
log("   both positive -> the virus raises polymerase on everything nearby, and the part of the")
log("   report that predicted a promoter deficit has to be corrected, not confirmed.")
log("\ndone")
