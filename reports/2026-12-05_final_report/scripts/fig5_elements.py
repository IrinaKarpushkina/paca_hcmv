#!/usr/bin/env python3
"""Figure 5 - near the viral genome distal elements keep their acetylation, promoters do not.

Both classes sit in the same 100-kb bins, so whatever distorts a bin distorts both: the opposite signs
cannot come from the compartment, mappability or coverage. Left panel: the coefficient on viral contact
for each class. Right panel: medians of Delta H3K27ac by tercile of viral contact.

Usage: python fig5_elements.py <step19_results_dir> <out_dir> [label]
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R, OUT = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
LAB = sys.argv[3] if len(sys.argv) > 3 else "inf72_r1"
OUT.mkdir(parents=True, exist_ok=True)
ECOV = ["activity", "GC_full", "CpG_oe", "log_dist"]
PCOV = ["prom_K27", "prom_GC", "prom_CpG_oe", "logTPM"]
C_T = "#6a4c93"      # distal, TEAD1+
C_N = "#2e7d32"      # distal, TEAD1-
C_P = "#c0392b"      # promoters

D = pd.read_csv(R / f"elements_viral_{LAB}.tsv.gz", sep="\t")
P = pd.read_csv(R / f"promoters_viral_{LAB}.tsv.gz", sep="\t")
D["cls"] = np.where(D.TEAD1_peak == 1, "TEAD1+", "TEAD1-")


def coef(d, y, cols):
    d = d[[y, "viral_norm", "E1"] + cols].replace([np.inf, -np.inf], np.nan).dropna()
    m = sm.OLS(d[y].astype(float),
               sm.add_constant(d[["viral_norm", "E1"] + cols].astype(float))).fit(cov_type="HC3")
    c = m.conf_int().loc["viral_norm"]
    return m.params["viral_norm"], c[0], c[1], len(d)


rows = [("дистальные\nс TEAD1", C_T) + coef(D[D.cls == "TEAD1+"], "dK27", ECOV),
        ("дистальные\nбез TEAD1", C_N) + coef(D[D.cls == "TEAD1-"], "dK27", ECOV),
        ("промоторы", C_P) + coef(P, "dprom_K27", PCOV)]

fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.2), gridspec_kw=dict(width_ratios=[1, 1.15], wspace=.3))

x = np.arange(len(rows))
for i, (lab, col, b, lo, hi, n) in enumerate(rows):
    ax[0].errorbar(i, b, yerr=[[b - lo], [hi - b]], marker="o", ms=10, lw=2.2, capsize=5, color=col)
    ax[0].text(i, lo - .012, f"n = {n:,}".replace(",", " "), ha="center", va="top",
               fontsize=8, color="#555")
ax[0].axhline(0, color="#444", lw=1)
ax[0].set_xticks(x)
ax[0].set_xticklabels([r[0] for r in rows])
ax[0].set_xlim(-.6, len(rows) - .4)
ax[0].set_ylabel("как меняется потеря H3K27ac\nс ростом контакта с вирусом")
ax[0].set_title("Знаки противоположны — и это в одних\nи тех же 100-кб бинах", fontsize=10.5)
ax[0].text(.02, .97, "выше нуля: рядом с вирусом теряет меньше", transform=ax[0].transAxes,
           fontsize=7.8, color="#666", va="top")
ax[0].margins(y=.22)
for s in ("top", "right"):
    ax[0].spines[s].set_visible(False)

for d, y, lab, col in [(D[D.cls == "TEAD1+"], "dK27", "дистальные с TEAD1", C_T),
                       (D[D.cls == "TEAD1-"], "dK27", "дистальные без TEAD1", C_N),
                       (P, "dprom_K27", "промоторы", C_P)]:
    q = d[[y, "viral_norm"]].replace([np.inf, -np.inf], np.nan).dropna().copy()
    q["t"] = pd.qcut(q.viral_norm.rank(method="first"), 3, labels=[0, 1, 2]).astype(int)
    med = q.groupby("t")[y].median()
    ax[1].plot([0, 1, 2], med.values, marker="o", ms=7, lw=1.8, color=col, label=lab)
ax[1].axhline(0, color="#888", lw=.8)
ax[1].set_xticks([0, 1, 2])
ax[1].set_xticklabels(["нижняя\nтреть", "середина", "верхняя\nтреть"])
ax[1].set_xlabel("контакт участка хромосомы с вирусным геномом (Hi-C, trans)")
ax[1].set_ylabel("медианное изменение H3K27ac\nпри инфекции, log2")
ax[1].set_title("Дистальные элементы рядом с вирусом сохраняются,\nпромоторы — нет", fontsize=10.5)
ax[1].legend(fontsize=8, frameon=False, loc="lower right")
for s in ("top", "right"):
    ax[1].spines[s].set_visible(False)

fig.savefig(OUT / "fig5_elements_vs_promoters.png", dpi=170, bbox_inches="tight")
print("written", OUT / "fig5_elements_vs_promoters.png")
for lab, _, b, lo, hi, n in rows:
    print(f"{lab.replace(chr(10), ' '):24s} {b:+.3f} [{lo:+.3f}; {hi:+.3f}] n={n}")
