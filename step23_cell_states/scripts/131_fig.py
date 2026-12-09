#!/usr/bin/env python3
"""Figure 9 - predefined programs across cell states (step 23).

A: what each program does along the viral-load axis, with the fibroblast-identity
   program and the interferon program picked out against all genes.
B: the integration - a program whose genes sit on bigger distal landscapes falls more.

Usage: python 131_fig.py <programs_by_state.tsv> <identity_vs_penalty.tsv> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PBS, IVP, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
OUT.mkdir(parents=True, exist_ok=True)
INK, MUT, GRID = "#2d3142", "#6b7280", "#e3e6ea"
VUL, PRO, IFN = "#c0392b", "#2e7d32", "#6a4c93"

P = pd.read_csv(PBS, sep="\t").set_index("program")
C = pd.read_csv(IVP, sep="\t")
AX = ["свидетели"] + [f"нагрузка {i}" for i in range(1, 6)]
x = np.arange(len(AX))

fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.4, 5.5))

# ---------------------------------------------------------------- panel A
for name in P.index:                                       # all programs, faint
    a1.plot(x, P.loc[name, AX].values, color="#c9ced6", lw=.8, alpha=.75, zorder=1)
IDENT = ["EPITHELIAL_MESENCHYMAL_TRANSITION", "UV_RESPONSE_DN", "ANGIOGENESIS"]
for name, col, lab in [(IDENT[0], VUL, "EMT (134 генов)"),
                       (IDENT[1], "#e07a5f", "UV Response Dn (82)"),
                       (IDENT[2], "#d98324", "Angiogenesis (16)"),
                       ("INTERFERON_ALPHA_RESPONSE", IFN, "Interferon α (32)"),
                       ("OXIDATIVE_PHOSPHORYLATION", PRO, "OxPhos (118)")]:
    if name in P.index:
        a1.plot(x, P.loc[name, AX].values, color=col, lw=2.4, marker="o", ms=5,
                label=lab, zorder=3)
a1.axhline(0, color=MUT, lw=1, ls=":")
a1.set_xticks(x)
a1.set_xticklabels(["свиде-\nтели", "1", "2", "3", "4", "5"])
a1.set_xlabel("состояние клетки: вирусная нагрузка →", color=INK)
a1.set_ylabel("медианный ответ программы, log2", color=INK)
a1.set_title("A. Программы по состояниям клеток\nсерое — все 45 программ Hallmark",
             fontsize=10.5, color=INK, loc="left")
a1.legend(frameon=False, fontsize=8.4, loc="lower left")
a1.grid(axis="y", color=GRID, lw=.7)
a1.set_axisbelow(True)
for s in ("top", "right"):
    a1.spines[s].set_visible(False)

# ---------------------------------------------------------------- panel B
y = P["нагрузка 5"].values
xx = P.median_elements.values
rho = pd.Series(xx).corr(pd.Series(y), method="spearman")
a2.scatter(xx, y, s=26, c=np.where(y < 0, VUL, PRO), alpha=.8, zorder=3,
           edgecolor="white", linewidth=.6)
b, a0 = np.polyfit(xx, y, 1)
xs = np.linspace(xx.min(), xx.max(), 50)
a2.plot(xs, a0 + b * xs, color=INK, lw=1.4, ls="--", zorder=2)
a2.axhline(0, color=MUT, lw=1, ls=":")
for name, dx, dy, ha in [("EPITHELIAL_MESENCHYMAL_TRANSITION", -8, 4, "right"),
                         ("UV_RESPONSE_DN", -8, -2, "right"),
                         ("ANGIOGENESIS", -8, 7, "right"),
                         ("INTERFERON_ALPHA_RESPONSE", 7, -14, "left"),
                         ("OXIDATIVE_PHOSPHORYLATION", 7, 4, "left"),
                         ("TNFA_SIGNALING_VIA_NFKB", -8, -11, "right")]:
    if name in P.index:
        a2.annotate(name.replace("_", " ").title(),
                    (P.loc[name, "median_elements"], P.loc[name, "нагрузка 5"]),
                    textcoords="offset points", xytext=(dx, dy), ha=ha,
                    fontsize=7.6, color=INK)
a2.set_xlim(xx.min() - 0.8, xx.max() + 0.8)
a2.set_xlabel("медианное число дистальных элементов у генов программы", color=INK)
a2.set_ylabel("ответ программы при нагрузке 5, log2", color=INK)
a2.set_title(f"B. Программа с большим ландшафтом падает сильнее\nSpearman ρ = {rho:+.2f}, "
             f"{len(P)} программ", fontsize=10.5, color=INK, loc="left")
a2.grid(color=GRID, lw=.7)
a2.set_axisbelow(True)
for s in ("top", "right"):
    a2.spines[s].set_visible(False)

fig.suptitle("Шаг 23. Предопределённые программы экспрессии по состояниям клеток "
             "(HFF, GSM5029518, 5 166 генов)", fontsize=11.5, color=INK, y=1.005)
fig.tight_layout()
fig.savefig(OUT / "fig9_programs_by_state.png", dpi=170, bbox_inches="tight")
print("written", OUT / "fig9_programs_by_state.png")
