#!/usr/bin/env python3
"""Figure 4a,b of the report - resistance is written in the promoter.

Left: the penalty beta ln(1+n) by how many of GABPA and NRF1 actually bind the promoter (ChIP-Atlas),
for the HS68 response and the matched NHDF TT-seq one. Right: the interaction motif x ln(1+n) against
binding x ln(1+n) for each factor - binding carries the effect, the motif is a noisy proxy - with the
promoter-GC control shown as the thing that does nothing.

Usage: python 112_fig_promoter.py [step21_results_dir] [out_dir]
Both default to step21_promoter_motifs/results, so the script also runs with no arguments.
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parents[1] / "results"
R = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
OUT = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE
OUT.mkdir(parents=True, exist_ok=True)
COV = ["prom_GC", "prom_CpG_oe", "logTPM", "log_len", "prom_ATAC", "prom_K27",
       "dT_dist", "dT_prom", "abc_TEAD1_share_HiChIP"]
RESP = [("dRNA", "HS68, 48 h", "#c0392b"), ("mle_TT_72h", "NHDF TT-seq, 72 h", "#1f6f8b")]

G = pd.read_csv(R / "genes_motifs_chip.tsv.gz", sep="\t")
G["ln1n"] = np.log1p(G.n_all)
G["n_chip"] = G[["GABPA_chip", "NRF1_chip"]].sum(axis=1)

fig, ax = plt.subplots(1, 2, figsize=(11.4, 4.3), gridspec_kw=dict(width_ratios=[1, 1.2], wspace=.34))

for y, lab, col in RESP:
    b, lo, hi, ns = [], [], [], []
    for k in [0, 1, 2]:
        d = G[G.n_chip == k][[y, "ln1n"] + COV].replace([np.inf, -np.inf], np.nan).dropna()
        m = sm.OLS(d[y].astype(float),
                   sm.add_constant(d[["ln1n"] + COV].astype(float))).fit(cov_type="HC3")
        c = m.conf_int().loc["ln1n"]
        b.append(m.params["ln1n"]); lo.append(c[0]); hi.append(c[1]); ns.append(len(d))
    xs = np.arange(3) + (0.05 if y == "dRNA" else -0.05)
    ax[0].errorbar(xs, b, yerr=[np.array(b) - lo, np.array(hi) - np.array(b)],
                   marker="o", ms=8, lw=1.9, capsize=4, color=col, label=lab)
    if y == "dRNA":
        for i, n in enumerate(ns):
            ax[0].text(i, 0.055, f"{n:,}".replace(",", " ") + " genes", ha="center",
                       fontsize=7.6, color="#555")
ax[0].axhline(0, color="#444", lw=1)
ax[0].set_xticks([0, 1, 2])
ax[0].set_xticklabels(["none", "one", "both"])
ax[0].set_xlabel("how many of GABPA and NRF1 bind the promoter (ChIP)")
ax[0].set_ylabel("penalty per ln(1+n), log2")
ax[0].set_ylim(-0.46, 0.1)
ax[0].set_title("A gene with a self-starting promoter\ndoes not depend on its enhancers", fontsize=10.5)
ax[0].legend(fontsize=8, frameon=False, loc="lower right")
for s in ("top", "right"):
    ax[0].spines[s].set_visible(False)


def ix(y, key):
    cols = list(dict.fromkeys([y, "ln1n", key] + COV))     # key may already be a covariate
    rest = [c for c in COV if c != key]
    d = G[cols].replace([np.inf, -np.inf], np.nan).dropna().copy()
    d["c_ln"] = d.ln1n - d.ln1n.mean()
    v = d[key]
    d["z"] = (v - v.mean()) / v.std() if v.nunique() > 2 else v
    d["ixt"] = d.c_ln * d.z
    m = sm.OLS(d[y].astype(float),
               sm.add_constant(d[["c_ln", "z", "ixt"] + rest].astype(float))).fit(cov_type="HC3")
    c = m.conf_int().loc["ixt"]
    return m.params["ixt"], c[0], c[1]


items = [("GABPA", "GABPA_hit", "GABPA_chip"), ("NRF1", "NRF1_hit", "NRF1_chip"),
         ("YY1", "YY1_hit", "YY1_chip")]
yv = np.arange(len(items))[::-1] * 1.0
for j, (name, mk, ck) in enumerate(items):
    yy = yv[j]
    for key, off, mkr, fc, lb in [(mk, +0.18, "s", "white", "motif"),
                                  (ck, -0.18, "o", None, "binding (ChIP)")]:
        b, lo, hi = ix("dRNA", key)
        ax[1].errorbar(b, yy + off, xerr=[[b - lo], [hi - b]], marker=mkr, ms=8, lw=1.8,
                       capsize=4, color="#2d3142", mfc=fc if fc else "#2d3142",
                       label=lb if j == 0 else None)
b, lo, hi = ix("dRNA", "prom_GC")
ax[1].errorbar(b, -1.0, xerr=[[b - lo], [hi - b]], marker="D", ms=7, lw=1.8, capsize=4,
               color="#9aa0a6", label="promoter GC (control)")
ax[1].axvline(0, color="#444", lw=1)
ax[1].set_yticks(list(yv) + [-1.0])
ax[1].set_yticklabels([i[0] for i in items] + ["promoter GC"])
ax[1].set_xlabel("interaction with ln(1+n), how much the penalty weakens")
ax[1].set_title("Binding carries the effect, the motif is a noisy\nproxy and GC does nothing", fontsize=10.5)
ax[1].legend(fontsize=7.8, frameon=False, loc="lower right")
ax[1].set_ylim(-1.6, 2.6)
for s in ("top", "right", "left"):
    ax[1].spines[s].set_visible(False)
ax[1].tick_params(axis="y", length=0)

fig.savefig(OUT / "fig_promoter_escape.png", dpi=170, bbox_inches="tight")
print("written", OUT / "fig_promoter_escape.png")
