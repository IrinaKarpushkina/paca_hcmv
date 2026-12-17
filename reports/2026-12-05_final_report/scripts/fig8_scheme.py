#!/usr/bin/env python3
"""Figure 8 - the mechanism as we end up describing it.

A drawing, not a measurement: every number on it comes from the figures and READMEs cited in the labels.

Usage: python fig8_scheme.py <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Circle

OUT = pathlib.Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)
INK, MUT = "#2d3142", "#6b7280"
VUL, PRO = "#c0392b", "#2e7d32"
VIR = "#6a4c93"

fig, ax = plt.subplots(figsize=(11.6, 6.4))
ax.set_xlim(0, 100); ax.set_ylim(0, 62); ax.axis("off")


def box(x, y, w, h, fc, ec, lw=1.3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.2",
                                fc=fc, ec=ec, lw=lw))


def arrow(x1, y1, x2, y2, col=MUT, lw=1.6, style="-|>"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style, color=col, lw=lw,
                                 mutation_scale=14, shrinkA=2, shrinkB=2))


ax.text(50, 59.5, "Что происходит с дистальной регуляцией хозяина при заражении HCMV",
        ha="center", fontsize=13, color=INK, weight="medium")

for x0, w, fc, ec, head, body in [
        (2, 28, "#fdf1f0", VUL, "1. Рано, ещё до репликации\nвирусной ДНК",
         "штраф уже полон в клетках\nс IE-программой: −0,146 против −0,084\n(шаг 18)"),
        (35, 30, "#f7f7fa", INK, "2. Падает продуктивность\nвсех дистальных элементов",
         "не только TEAD1-плеча: β при ln(1+n) =\n−0,225 [−0,268; −0,183] — чем больше\nэлементов, тем больше терять"),
        (69, 29, "#f3f0f8", VIR, "3. Но не везде одинаково",
         "рядом с вирусным геномом штраф\nпочти исчезает: −0,11 против −0,49\n(шаг 19)")]:
    box(x0, 40.5, w, 15, fc, ec)
    ax.text(x0 + w / 2, 53.6, head, ha="center", va="top", fontsize=9.5, color=ec,
            weight="medium", linespacing=1.35)
    ax.text(x0 + w / 2, 46.6, body, ha="center", va="top", fontsize=8.2, color=INK,
            linespacing=1.5)

arrow(31.5, 48, 34.5, 48)
arrow(66, 48, 68.5, 48)

# --- 3. two genes
ax.text(50, 37.0, "4. Исход гена решают две вещи, и обе — про независимость от подвоза коактиваторов",
        ha="center", fontsize=10.5, color=INK, weight="medium")

for x0, col, title, promlab, ellab, res in [
        (4, VUL, "уязвимый ген", "промотор слабый:\nнет GABPA / NRF1 / YY1",
         "ландшафт из настоящих\nэнхансеров (p300, YAP1)", "штраф −0,30"),
        (53, PRO, "устойчивый ген", "промотор самостартующий:\nGABPA и/или NRF1 связаны",
         "ландшафт архитектурный\n(CTCF)", "штраф −0,09 … 0")]:
    box(x0, 5, 43, 28, "#ffffff", col, lw=1.6)
    ax.text(x0 + 21.5, 30, title, ha="center", fontsize=10.5, color=col, weight="medium")
    # gene cartoon: line with TSS arrow and enhancers
    yline = 22
    ax.plot([x0 + 4, x0 + 39], [yline, yline], color="#cbd2d9", lw=2, zorder=1)
    for dx in (7, 14, 28, 35):
        c = "#d8c7e8" if col == PRO else "#f2b8b2"
        ax.add_patch(Rectangle((x0 + dx - 1.4, yline - 1.1), 2.8, 2.2, fc=c,
                               ec=col, lw=.9, zorder=2))
        ax.plot([x0 + dx, x0 + 21.5], [yline - 1.2, yline - 3.4], color="#cbd2d9", lw=.8, zorder=1)
    ax.add_patch(Circle((x0 + 21.5, yline), 1.9, fc=col, ec="white", lw=1.2, zorder=3))
    ax.text(x0 + 21.5, 26.3, "дистальные элементы", ha="center", fontsize=7.8, color=MUT)
    ax.text(x0 + 21.5, 15.0, promlab, ha="center", fontsize=8.4, color=INK, linespacing=1.4)
    ax.text(x0 + 21.5, 10.2, ellab, ha="center", fontsize=8.4, color=INK, linespacing=1.4)
    ax.text(x0 + 21.5, 6.3, res, ha="center", fontsize=9.2, color=col, weight="medium")

ax.text(50, 2.0, "шаги 7, 13–15, 18, 19, 21, 22; числа — в README соответствующих шагов",
        ha="center", fontsize=7.6, color=MUT)

fig.savefig(OUT / "fig8_mechanism.png", dpi=170, bbox_inches="tight")
print("written", OUT / "fig8_mechanism.png")
