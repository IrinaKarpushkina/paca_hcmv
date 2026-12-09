#!/usr/bin/env python3
"""Step 19d - the same interaction in the cells the Hi-C was measured in.

The Hi-C that gives the viral contact score is NHDF at 72 and 96 h, while dRNA is HS68 at 48 h, so the
main result crosses cell types. The NHDF TT-seq and total-RNA responses of step 7 are the matched
measurement: mle_TT_72h is the same cells at the same hour as the inf72 Hi-C. The interaction
ln(1+n) x viral contact is refitted for every response, with the compartment, the pseudo-virus and the
expression level each given their own interaction.

Usage: python 93_matched_cells.py <label> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

LAB, OUT = sys.argv[1], pathlib.Path(sys.argv[2])
REP = open(OUT / f"report_matched_{LAB}.txt", "w", encoding="utf8")
RESP = [("dRNA", "HS68 48 h, total RNA"), ("mle_TT_72h", "NHDF 72 h, TT-seq (the Hi-C cells)"),
        ("mle_TT_96h", "NHDF 96 h, TT-seq"), ("mle_total_72h", "NHDF 72 h, total RNA"),
        ("mle_total_96h", "NHDF 96 h, total RNA")]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


D = pd.read_csv(OUT / f"genes_pseudo_{LAB}.tsv.gz", sep="\t")
D["ln1n"] = np.log1p(D.n_all)
log(f"=== step 19d, viral contact from {LAB} ===")

rows = []
for y, name in RESP:
    if y not in D.columns:
        log(f"{y}: not in the table")
        continue
    d = D[[y, "ln1n", "viral_norm", "pseudo_norm", "E1", "logTPM"]].replace(
        [np.inf, -np.inf], np.nan).dropna().copy()
    for c in ["viral_norm", "pseudo_norm", "E1", "logTPM"]:
        d["z_" + c] = (d[c] - d[c].mean()) / d[c].std()
    d["c_ln"] = d.ln1n - d.ln1n.mean()
    ix = []
    for c in ["viral_norm", "pseudo_norm", "E1", "logTPM"]:
        d["ix_" + c] = d.c_ln * d["z_" + c]
        ix.append("ix_" + c)
    cols = ["c_ln"] + ["z_" + c for c in ["viral_norm", "pseudo_norm", "E1", "logTPM"]] + ix
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[cols].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"\n{y}  ({name}), n={len(d)}")
    log(f"   penalty at the mean of every score: {m.params['c_ln']:+.3f} "
        f"[{ci.loc['c_ln', 0]:+.3f}; {ci.loc['c_ln', 1]:+.3f}]")
    log(f"   ln(1+n) x viral contact:            {m.params['ix_viral_norm']:+.3f} "
        f"[{ci.loc['ix_viral_norm', 0]:+.3f}; {ci.loc['ix_viral_norm', 1]:+.3f}] "
        f"p={m.pvalues['ix_viral_norm']:.1e}")
    log(f"   ln(1+n) x pseudo-virus:             {m.params['ix_pseudo_norm']:+.3f} "
        f"[{ci.loc['ix_pseudo_norm', 0]:+.3f}; {ci.loc['ix_pseudo_norm', 1]:+.3f}] "
        f"p={m.pvalues['ix_pseudo_norm']:.1e}")
    log(f"   ln(1+n) x E1:                       {m.params['ix_E1']:+.3f} "
        f"[{ci.loc['ix_E1', 0]:+.3f}; {ci.loc['ix_E1', 1]:+.3f}] p={m.pvalues['ix_E1']:.1e}")
    log(f"   viral contact, main effect:         {m.params['z_viral_norm']:+.3f} "
        f"[{ci.loc['z_viral_norm', 0]:+.3f}; {ci.loc['z_viral_norm', 1]:+.3f}] "
        f"p={m.pvalues['z_viral_norm']:.1e}")
    # penalty at low and high viral contact, for the table
    d["vt"] = pd.qcut(d.viral_norm.rank(method="first"), 3, labels=["low", "mid", "high"])
    pen = {}
    for t in ["low", "high"]:
        s = d[d.vt == t]
        mm = sm.OLS(s[y].astype(float),
                    sm.add_constant(s[["ln1n", "E1", "logTPM"]].astype(float))).fit(cov_type="HC3")
        pen[t] = (mm.params["ln1n"], mm.conf_int().loc["ln1n"].tolist())
    log(f"   penalty at low viral contact {pen['low'][0]:+.3f} "
        f"[{pen['low'][1][0]:+.3f}; {pen['low'][1][1]:+.3f}], "
        f"at high {pen['high'][0]:+.3f} [{pen['high'][1][0]:+.3f}; {pen['high'][1][1]:+.3f}]")
    rows.append(dict(response=y, what=name, n=len(d), penalty_mean=m.params["c_ln"],
                     ix_viral=m.params["ix_viral_norm"], ix_viral_p=m.pvalues["ix_viral_norm"],
                     ix_pseudo=m.params["ix_pseudo_norm"], ix_E1=m.params["ix_E1"],
                     main_viral=m.params["z_viral_norm"],
                     penalty_low=pen["low"][0], penalty_high=pen["high"][0]))
pd.DataFrame(rows).to_csv(OUT / f"matched_{LAB}.tsv", sep="\t", index=False)
log("\ndone")
