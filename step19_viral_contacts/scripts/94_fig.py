#!/usr/bin/env python3
"""Step 19e - figure: the landscape-size penalty against contact with the viral genome.

Left: the penalty beta ln(1+n) in terciles of viral contact and of the pseudo-virus (trans contacts
with host chromosomes), for the HS68 response and for the NHDF TT-seq response of the same cells and
hour as the Hi-C. Right: host profiles of viral 10-kb windows against the ceiling set by counting
noise - the viral genome lands on the host as one object.

Usage: python 94_fig.py <label> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LAB, OUT = sys.argv[1], pathlib.Path(sys.argv[2])
D = pd.read_csv(OUT / f"genes_pseudo_{LAB}.tsv.gz", sep="\t")
D["ln1n"] = np.log1p(D.n_all)
RESP = [("dRNA", "HS68, 48 ч"), ("mle_TT_72h", "NHDF TT-seq, 72 ч\n(клетки того же Hi-C)")]
SC = [("viral_norm", "контакт с вирусным геномом", "o", "-"),
      ("pseudo_norm", "псевдо-вирус (контроль)", "s", "--")]
COL = {"dRNA": "#c0392b", "mle_TT_72h": "#1f6f8b"}

fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.3), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=.28))

for y, yl in RESP:
    for sc, scl, mk, ls in SC:
        d = D[[y, "ln1n", sc, "E1", "logTPM"]].replace([np.inf, -np.inf], np.nan).dropna().copy()
        d["t"] = pd.qcut(d[sc].rank(method="first"), 3, labels=[0, 1, 2]).astype(int)
        b, lo, hi = [], [], []
        for t in range(3):
            s = d[d.t == t]
            m = sm.OLS(s[y].astype(float),
                       sm.add_constant(s[["ln1n", "E1", "logTPM"]].astype(float))).fit(cov_type="HC3")
            c = m.conf_int().loc["ln1n"]
            b.append(m.params["ln1n"]); lo.append(c[0]); hi.append(c[1])
        x = np.arange(3) + (0.06 if y == "dRNA" else -0.06)
        ax[0].errorbar(x, b, yerr=[np.array(b) - lo, np.array(hi) - np.array(b)],
                       marker=mk, ls=ls, lw=1.5, ms=7, capsize=3, color=COL[y],
                       mfc=COL[y] if mk == "o" else "white",
                       label=f"{yl.splitlines()[0]} — {scl}")
ax[0].axhline(0, color="#888", lw=.8)
ax[0].set_xticks(range(3))
ax[0].set_xticklabels(["нижняя\nтреть", "середина", "верхняя\nтреть"])
ax[0].set_xlabel("контакт участка хромосомы с вирусным геномом (Hi-C, trans)")
ax[0].set_ylabel("β при ln(1+n): штраф за размер\nдистального ландшафта, log2")
ax[0].set_title("Там, где вирусный геном рядом, дистальные элементы\nпродолжают работать", fontsize=10.5)
ax[0].legend(fontsize=7.6, frameon=False, loc="upper left")
for s in ("top", "right"):
    ax[0].spines[s].set_visible(False)

# right panel: between-window vs ceiling
labs, btw, ceil = [], [], []
for L in ["inf72_r1", "inf96_r2"]:
    f = OUT / f"report_viral_stats_{L}.txt"
    if not f.exists():
        continue
    txt = f.read_text(encoding="utf8")
    import re
    bw = float(re.search(r"between windows: median ([\d.]+)", txt).group(1))
    ce = float(re.search(r"Spearman-Brown of the split-half\): ([\d.]+)", txt).group(1))
    labs.append({"inf72_r1": "HCMV, 72 ч", "inf96_r2": "HCMV, 96 ч"}[L]); btw.append(bw); ceil.append(ce)
x = np.arange(len(labs))
ax[1].bar(x - .18, ceil, .34, color="#b9c6d1", label="потолок из шума счёта\n(половины одного окна)")
ax[1].bar(x + .18, btw, .34, color="#6a4c93", label="между разными окнами\nвирусного генома")
for i, (c, b) in enumerate(zip(ceil, btw)):
    ax[1].text(i, max(c, b) + .02, f"{b / c:.2f}×", ha="center", fontsize=9)
ax[1].set_xticks(x); ax[1].set_xticklabels(labs)
ax[1].set_ylim(0, max(max(ceil), max(btw)) * 1.35)
ax[1].set_ylabel("корреляция профилей контактов\nпо хозяйскому геному (Spearman)")
ax[1].set_title("Разные участки вирусного генома садятся\nодинаково: вирус — один объект", fontsize=10.5)
ax[1].legend(fontsize=7.6, frameon=False)
for s in ("top", "right"):
    ax[1].spines[s].set_visible(False)

fig.savefig(OUT / "fig_viral_contacts.png", dpi=170, bbox_inches="tight")
print("written", OUT / "fig_viral_contacts.png")
