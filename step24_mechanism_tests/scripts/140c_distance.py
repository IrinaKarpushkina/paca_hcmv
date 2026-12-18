#!/usr/bin/env python3
"""Step 24, B1 final. Near the virus the mark survives everywhere, the contact only at short range.

The diagnostic found what flips the sign: log_dist. Elements near the virus sit closer to their
genes (Spearman -0.294), and contact falls with distance anyway (-0.454), so the raw association
of viral contact with dC is mostly distance. Within distance terciles the picture is not flat:

    near (<~ tercile 1)   dC  -0.182 -> +0.063   with viral contact
    middle                dC  -0.387 -> -0.429
    far                   dC  -0.629 -> -0.963

i.e. viral proximity helps short-range links and hurts long-range ones, while dH3K27ac improves in
every stratum. This script tests that formally with an interaction and reports it for both deltas.

Usage: python 140c_distance.py <elements_viral.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

EL, OUT = (pathlib.Path(p) for p in sys.argv[1:3])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_distance.txt", "w", encoding="utf8")
COV = ["activity", "GC_full", "CpG_oe", "log_dist", "E1"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


E = pd.read_csv(EL, sep="\t")
E = E[["dC", "dK27", "dATAC", "viral_norm", "TEAD1_peak", "gene_id"] + COV].replace(
    [np.inf, -np.inf], np.nan).dropna()
# centre both, so the main effect is read at the average element
E["v"] = E.viral_norm - E.viral_norm.mean()
E["ld"] = E.log_dist - E.log_dist.mean()
E["v_ld"] = E.v * E.ld
log("=== step 24 / B1 final: viral proximity, distance, and what survives ===")
log(f"elements: {len(E)}; log_dist is log10 of the distance to the TSS; both terms centred")
log(f"median distance: {10 ** E.log_dist.median() / 1000:.0f} kb")

log("\n1. interaction viral contact x distance")
log(f"   {'delta':10s} {'viral':>22s} {'distance':>22s} {'interaction':>24s} {'p(int)':>9s}")
rows = []
for y, ylab in [("dC", "contact"), ("dK27", "H3K27ac"), ("dATAC", "ATAC")]:
    xs = ["v", "ld", "v_ld", "activity", "GC_full", "CpG_oe", "E1", "TEAD1_peak"]
    d = E[[y] + xs]
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[xs].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {ylab:10s} {m.params['v']:+8.3f} [{ci.loc['v', 0]:+6.3f};{ci.loc['v', 1]:+6.3f}]"
        f" {m.params['ld']:+8.3f} [{ci.loc['ld', 0]:+6.3f};{ci.loc['ld', 1]:+6.3f}]"
        f" {m.params['v_ld']:+8.3f} [{ci.loc['v_ld', 0]:+6.3f};{ci.loc['v_ld', 1]:+6.3f}]"
        f" {m.pvalues['v_ld']:9.1e}")
    rows.append({"delta": ylab, "viral": m.params["v"], "dist": m.params["ld"],
                 "interaction": m.params["v_ld"], "p_int": m.pvalues["v_ld"]})
pd.DataFrame(rows).to_csv(OUT / "distance_interaction.tsv", sep="\t", index=False,
                          float_format="%.4f")

log("\n2. the effect of viral contact inside distance bins (same covariates, no interaction)")
cuts = [0, 2e4, 5e4, 1.5e5, np.inf]
labs = ["< 20 kb", "20-50 kb", "50-150 kb", "> 150 kb"]
E["dbin"] = pd.cut(10 ** E.log_dist, cuts, labels=labs)
for y, ylab in [("dC", "contact"), ("dK27", "H3K27ac")]:
    log(f"   {ylab}:")
    for lab in labs:
        s = E[E.dbin == lab]
        if len(s) < 200:
            log(f"      {lab:10s} n={len(s)} - too few")
            continue
        xs = ["viral_norm", "activity", "GC_full", "CpG_oe", "log_dist", "E1", "TEAD1_peak"]
        m = sm.OLS(s[y].astype(float), sm.add_constant(s[xs].astype(float))).fit(cov_type="HC3")
        ci = m.conf_int()
        log(f"      {lab:10s} n={len(s):6d}  {m.params['viral_norm']:+.3f} "
            f"[{ci.loc['viral_norm', 0]:+.3f}; {ci.loc['viral_norm', 1]:+.3f}]  "
            f"p={m.pvalues['viral_norm']:.1e}")

log("\n3. at what distance does the effect on the contact cross zero?")
r = [x for x in rows if x["delta"] == "contact"][0]
if r["interaction"]:
    ld0 = E.log_dist.mean() - r["viral"] / r["interaction"]
    log(f"   -beta_viral / beta_interaction, back on the raw scale: {10 ** ld0 / 1000:.0f} kb")
    log("   closer than that, viral proximity helps the contact; further, it hurts it")

log("\n4. the same split for the gene-level response, as a sanity check")
G = pd.read_csv(EL, sep="\t")
G["near"] = (G.log_dist < np.log10(50_000)).astype(int)
agg = G.groupby(["gene_id", "near"]).agg(v=("viral_norm", "mean"), dc=("dC", "mean"),
                                         dk=("dK27", "mean"), n=("dC", "size")).reset_index()
for near, lab in [(1, "near elements (<50 kb)"), (0, "far elements (>50 kb)")]:
    s = agg[agg.near == near]
    log(f"   {lab:24s} genes={len(s):5d}  Spearman(viral, mean dContact) = "
        f"{s.v.corr(s.dc, method='spearman'):+.3f}   (mean dH3K27ac) = "
        f"{s.v.corr(s.dk, method='spearman'):+.3f}")

log("\ndone")
