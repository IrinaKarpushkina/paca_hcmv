#!/usr/bin/env python3
"""Copy the freshly drawn report figures to outputs/figures/ under the numbers used in the report.

Each figure is drawn by its own step script into that step's folder (see the pixi tasks fig1 ... fig5).
This script only gathers them in one place so that they are easy to compare with report.pdf.
"""
import shutil
import sys

from hcmv.paths import REPO

FIGURES = {
    "fig1_landscape_size.png": "step07_h1_mechanism/results/fig_step27_landscape_liability.png",
    "fig2_single_cells.png": "step15_single_cell/results/fig_step15_single_cell.png",
    "fig3_where_penalty_acts.png": "step24_mechanism_tests/results/fig10_mechanism.png",
    "fig4ab_promoter_escape.png": "reports/2026-12-05_final_report/figures/fig6_promoter_decides.png",
    "fig4cd_landscape_factors.png": "reports/2026-12-05_final_report/figures/fig7_landscape_composition.png",
    "fig5_viral_contacts.png": "step19_viral_contacts/results/fig_viral_contacts.png",
}

out = REPO / "outputs" / "figures"
out.mkdir(parents=True, exist_ok=True)
missing = 0
for name, src in FIGURES.items():
    p = REPO / src
    if not p.exists():
        print(f"MISSING {src}")
        missing += 1
        continue
    shutil.copy2(p, out / name)
    print(f"{name:32s} <- {src}")
print(f"\n{len(FIGURES) - missing} figures in {out.relative_to(REPO)}/")
sys.exit(1 if missing else 0)
