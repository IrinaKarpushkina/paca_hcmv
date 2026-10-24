#!/usr/bin/env python3
"""Backup-slide figure: the landscape effect under every alternative explanation tested (steps 6, 7, 10).
Numbers are copied from the step reports (step 6 H1_effect_after_adjustment.tsv, step 7 report_why/neigh,
step 10 alternatives_summary.tsv). Run from the repo root."""
from pathlib import Path
import pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

R = Path('.').resolve(); OUT = R / 'vadim_step10_alternatives' / 'results'
A = pd.read_csv(OUT / 'alternatives_summary.tsv', sep='\t')
def g(model, term): r = A[(A.model == model) & (A.term == term)].iloc[0]; return r.beta, r.lo, r.hi
H6 = pd.read_csv(R / 'vadim_step6_h1_explain' / 'results' / 'H1_effect_after_adjustment.tsv', sep='\t').set_index('model')
def h6(k): r = H6.loc[k]; return r.beta, r.lo, r.hi

left = [  # H1 contrast: small TEAD1 tercile, manyAlt vs TEAD1-only
    ('Reference (TEAD1 loss + gene class)', g('H1 contrast', 'manyAlt'), 'ref'),
    ('+ total landscape size', h6('M2 + A_hub_size'), 'old'),
    ('+ promoter change (K27, ATAC, TEAD1)', h6('M2 + B_promoter_change'), 'old'),
    ('+ gene length, exons, CpG', h6('M2 + C_gene_architecture'), 'old'),
    ('+ loop retention in HCMV', h6('M2 + D_loops'), 'old'),
    ('+ all of the above', h6('M2 + ALL'), 'old'),
    ('+ read depth (baseMean)', g('H1 + baseMean', 'manyAlt'), 'new'),
    ('+ baseMean + TPM', g('H1 + baseMean + TPM', 'manyAlt'), 'new'),
]
right = [  # Model 2: slope of log(1 + n distal elements)
    ('Reference (Model 2)', g('Model 2', 'ln_all'), 'ref'),
    ("+ activity loss of the gene's own elements", (-0.230, -0.272, -0.187), 'old'),
    ('+ GC and motifs of its elements', (-0.234, -0.277, -0.191), 'old'),
    ('+ neighbouring genes (domain shutdown)', (-0.211, -0.253, -0.168), 'old'),
    ('+ read depth (baseMean)', g('Model 2 + baseMean', 'ln_all'), 'new'),
    ('  lowest baseMean quartile', g('Model 2, baseMean Q1', 'ln_all'), 'new'),
    ('  highest baseMean quartile', g('Model 2, baseMean Q4', 'ln_all'), 'new'),
    ('+ super-enhancer-like cluster', g('Model 2 + hasSE', 'ln_all'), 'new'),
    ('+ element sharing between genes', g('Model 2 + sharing', 'ln_all'), 'new'),
    ('NHDF total 72 h, unshrunk LFC', g('NHDF total_72h MLE: Model 2', 'ln_all'), 'new'),
    ('NHDF TT-seq 72 h, unshrunk LFC', g('NHDF TT_72h MLE: Model 2', 'ln_all'), 'new'),
]
col = {'ref': '#222222', 'old': '#4C78A8', 'new': '#E45756'}
fig, axes = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw=dict(wspace=0.95))
for ax, rows, title, band in [
        (axes[0], left, 'H1 contrast: manyAlt vs TEAD1-only\n(small TEAD1 tercile, 259 vs 872 genes)', (-0.127, 0.131)),
        (axes[1], right, 'Model 2: penalty per log(1 + distal elements)\n(6,426 genes)', (-0.019, 0.052))]:
    n = len(rows)
    ax.axvspan(*band, color='#dddddd', zorder=0, label='permutation null, 95 %')
    ax.axvline(0, color='#888888', lw=0.8)
    for i, (lab, (b, lo, hi), k) in enumerate(rows):
        y = n - 1 - i
        ax.plot([lo, hi], [y, y], color=col[k], lw=2); ax.plot(b, y, 'o', color=col[k], ms=7)
    ax.set_yticks(range(n)); ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=9)
    ax.set_xlabel('effect on log2FC(HCMV / mock)'); ax.set_title(title, fontsize=10)
    ax.set_xlim(-0.6, 0.2)
from matplotlib.lines import Line2D
h = [Line2D([], [], color=col['ref'], marker='o', label='reference'),
     Line2D([], [], color=col['old'], marker='o', label='tested before (steps 6–7)'),
     Line2D([], [], color=col['new'], marker='o', label='new checks (step 10)'),
     plt.Rectangle((0, 0), 1, 1, color='#dddddd', label='permutation null, 95 %')]
fig.legend(handles=h, loc='lower center', ncol=4, frameon=False, fontsize=9)
fig.suptitle('The landscape effect survives every alternative explanation we tested', fontsize=12, y=0.99)
fig.subplots_adjust(left=0.24, right=0.98, bottom=0.17, top=0.86)
for p in [OUT / 'fig_backup_robustness.png', R / 'vadim_midterm_presentation' / 'figures' / 'B1_robustness.png']:
    fig.savefig(p, dpi=200)
print('written')
