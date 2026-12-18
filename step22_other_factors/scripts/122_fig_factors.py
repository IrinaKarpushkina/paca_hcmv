#!/usr/bin/env python3
"""Figure 4c,d of the report - what the landscape is made of decides too, and there is no second TEAD1.

Left: the gene-level interaction (share of the gene's elements carrying a factor) x ln(1+n), for every
factor with real fibroblast ChIP, both responses. Only CTCF is robustly on the protective side.
Right: YAP1 looked like a separate axis but its binding lies inside TEAD1 elements, and within them it
adds nothing.

Usage: python 122_fig_factors.py [step22_results_dir] [out_dir]
Both default to step22_other_factors/results, so the script also runs with no arguments.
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
T = pd.read_csv(R / "factor_effects.tsv", sep="\t")
E = pd.read_csv(R / "elements_factors.tsv.gz", sep="\t")

A = T[T.level == "gene_dRNA"].set_index("factor")
B = T[T.level == "gene_mle_TT_72h"].set_index("factor")
fac = [f for f in A.index if f in B.index]
fac = sorted(fac, key=lambda f: A.loc[f, "beta"])
fig, ax = plt.subplots(1, 2, figsize=(11.6, 4.4), gridspec_kw=dict(width_ratios=[1.35, 1], wspace=.3))

y = np.arange(len(fac))
for df, off, col, mk, lab in [(A, +0.16, "#c0392b", "o", "HS68, 48 h"),
                              (B, -0.16, "#1f6f8b", "s", "NHDF TT-seq, 72 h")]:
    b = df.loc[fac, "beta"].to_numpy()
    lo = df.loc[fac, "lo"].to_numpy()
    hi = df.loc[fac, "hi"].to_numpy()
    ax[0].errorbar(b, y + off, xerr=[b - lo, hi - b], ls="none", marker=mk, ms=7, lw=1.6,
                   capsize=3, color=col, label=lab)
ax[0].axvline(0, color="#444", lw=1)
ax[0].set_yticks(y)
ax[0].set_yticklabels(fac)
ax[0].set_xlabel("interaction of the factor share of the landscape with ln(1+n)")
ax[0].set_title("Of 15 factors only CTCF stands out,\nand it weakens the penalty", fontsize=10.5)
ax[0].legend(fontsize=8, frameon=False, loc="lower right")
ax[0].text(0.012, -0.9, "weaker penalty →", fontsize=7.8, color="#666")
ax[0].text(-0.012, -0.9, "← stronger penalty", fontsize=7.8, color="#666", ha="right")
for s in ("top", "right", "left"):
    ax[0].spines[s].set_visible(False)
ax[0].tick_params(axis="y", length=0)

# right: YAP1 inside and outside TEAD1
share = E.groupby(E.TEAD1_peak == 1).YAP1.mean()
ax2 = ax[1]
bars = ax2.bar([0, 1], [share.get(False, np.nan), share.get(True, np.nan)], width=.5,
               color=["#9aa0a6", "#6a4c93"])
for b_, v in zip(bars, [share.get(False, 0), share.get(True, 0)]):
    ax2.text(b_.get_x() + b_.get_width() / 2, v + .012, f"{v:.1%}", ha="center", fontsize=9.5)
ax2.set_xticks([0, 1])
ax2.set_xticklabels(["elements\nwithout TEAD1", "elements\nwith TEAD1"])
ax2.set_ylabel("share of elements bound by YAP1")
ax2.set_ylim(0, .46)
ax2.set_title("YAP1 is not a separate axis but a subset\nof the TEAD1 elements", fontsize=10.5)
for s in ("top", "right"):
    ax2.spines[s].set_visible(False)

ECOV = ["activity", "GC_full", "CpG_oe", "log_dist"]
txt = []
for flag, lab in [(1, "within TEAD1 elements"), (0, "among elements without TEAD1")]:
    d = E[E.TEAD1_peak == flag][["dK27", "YAP1"] + ECOV].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d.dK27.astype(float),
               sm.add_constant(d[["YAP1"] + ECOV].astype(float))).fit(cov_type="HC3")
    c = m.conf_int().loc["YAP1"]
    txt.append(f"YAP1 contribution to ΔH3K27ac {lab}:\n   {m.params['YAP1']:+.3f} [{c[0]:+.3f}; {c[1]:+.3f}]")
ax2.text(.5, -.22, "   ".join(t.replace("\n   ", " ") for t in txt), transform=ax2.transAxes,
         fontsize=8.2, color="#333", ha="center", va="top", linespacing=1.5,
         bbox=dict(boxstyle="round,pad=0.5", fc="#f4f4f6", ec="#ddd"))

fig.savefig(OUT / "fig_landscape_factors.png", dpi=170, bbox_inches="tight")
print("written", OUT / "fig_landscape_factors.png")
