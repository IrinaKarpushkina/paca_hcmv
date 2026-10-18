#!/usr/bin/env python3
"""Slide figures F2 (locus cartoon with model terms), F4 (dose-response), F6 (distal vs promoter signal share).
Run from the repo root. Needs only numpy, pandas, matplotlib."""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch, Ellipse, Rectangle

R = Path('.').resolve(); OUT = R / 'vadim_midterm_presentation' / 'figures'
ORANGE, BLUE, GREY, DARK = '#e6550d', '#3182bd', '#969696', '#252525'
plt.rcParams.update({'font.size': 14, 'axes.spines.top': False, 'axes.spines.right': False})

# ---------------------------------------------------------------- F4 dose-response
D = pd.read_csv(R / 'vadim_step7_h1_mechanism' / 'results' / 'genes_final.tsv.gz', sep='\t')
D = D[np.isfinite(D.dRNA) & np.isfinite(D.l_sum_cc)].copy()
D['dec'] = pd.qcut(D.l_sum_cc, 10, labels=False, duplicates='drop')
g = D.groupby('dec').agg(med=('dRNA', 'median'), q1=('dRNA', lambda x: x.quantile(.25)),
                         q3=('dRNA', lambda x: x.quantile(.75)), n_el=('n_all', 'median'),
                         down=('dRNA', lambda x: (x < 0).mean())).reset_index()
fig, ax = plt.subplots(figsize=(8, 5.2))
ax.fill_between(g.dec, g.q1, g.q3, color=BLUE, alpha=.18, lw=0, label='interquartile range')
ax.plot(g.dec, g.med, 'o-', color=BLUE, lw=2.5, ms=8, label='median')
ax.axhline(0, color=DARK, lw=.8)
for i, r in g.iterrows():
    ax.text(r.dec, r.q3 + .08, f'{100*r.down:.0f}%', ha='center', fontsize=10, color=GREY)
ax.text(9.35, g.q3.iloc[-1] + .08, 'genes\ndown', fontsize=9, color=GREY, va='bottom')
for name, col in [('OLFML3', ORANGE), ('COL16A1', DARK)]:
    r = D[D.gene_name == name]
    if len(r):
        r = r.iloc[0]; x = r.dec + .15
        ax.scatter([x], [max(r.dRNA, -2.9)], s=70, color=col, zorder=5, edgecolor='white')
        ax.annotate(f'{name}\n{int(r.n_all)} elements', (x, max(r.dRNA, -2.9)), xytext=(-75, 0),
                    textcoords='offset points', fontsize=10, color=col, va='center')
ax.set_xticks(g.dec); ax.set_xticklabels([f'{int(v)}' for v in g.n_el])
ax.set_xlabel('distal elements per gene (median of each decile of distal input)')
ax.set_ylabel('ΔRNA, log2 (HCMV / mock)')
ax.set_ylim(-3.1, 1.3)
ax.set_title('The more distal inputs a gene relies on, the more it loses', fontsize=14, loc='left')
ax.legend(frameon=False, fontsize=10, loc='lower left')
fig.tight_layout(); fig.savefig(OUT / 'new_F4_dose_response.png', dpi=220); plt.close(fig)

# ---------------------------------------------------------------- F6 signal share distal vs promoters
C = pd.read_csv(R / 'vadim_step8_normalisation' / 'results' / 'bpm_class_change.tsv', sep='\t')
C = C[C.cls.isin(['distal_active', 'prom_other', 'prom_HK'])]
lab = {'distal_active': 'distal\nenhancers', 'prom_other': 'promoters', 'prom_HK': 'housekeeping\npromoters'}
fig, axs = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
for ax, assay in zip(axs, ['H3K27ac', 'ATAC']):
    c = C[C.assay == assay].set_index('cls').loc[['distal_active', 'prom_other', 'prom_HK']]
    cols = [BLUE if v < 0 else ORANGE for v in c.median_log2FC]
    ax.bar(range(3), c.median_log2FC, color=cols, width=.6)
    for i, v in enumerate(c.median_log2FC):
        ax.text(i, v + (0.05 if v >= 0 else -0.05), f'{v:+.2f}', ha='center', va='bottom' if v >= 0 else 'top', fontsize=12)
    ax.axhline(0, color=DARK, lw=.8)
    ax.set_xticks(range(3)); ax.set_xticklabels([lab[k] for k in c.index], fontsize=11)
    ax.set_title(assay, fontsize=14)
axs[0].set_ylabel('median log2 (HCMV / mock)')
axs[0].set_ylim(-1.15, .7)
fig.suptitle('Infection drains signal from distal enhancers; promoters hold', fontsize=14, x=.02, ha='left')
fig.tight_layout(); fig.savefig(OUT / 'backup_F6_distal_vs_promoter.png', dpi=220); plt.close(fig)

# ---------------------------------------------------------------- F2 locus cartoon with model terms
fig, ax = plt.subplots(figsize=(12, 5.2)); ax.set_xlim(0, 12); ax.set_ylim(-1.9, 3.6); ax.axis('off')
ax.plot([0.3, 11.7], [0, 0], color=DARK, lw=2.5)                                      # DNA
ax.add_patch(Rectangle((5.6, -0.22), 1.6, 0.44, color=DARK))                         # gene body
ax.add_patch(FancyArrowPatch((5.6, 0.22), (6.3, 0.7), connectionstyle='angle,angleA=90,angleB=0,rad=0',
                             arrowstyle='-|>', mutation_scale=18, lw=2, color=DARK))  # TSS arrow
ax.text(6.4, -0.62, 'gene', ha='center', fontsize=13)
ax.text(5.55, -1.05, 'promoter: TEAD1 peak?  ΔTEAD1_prom\n+ covariates: ATAC, H3K27ac, CpG, expression',
        ha='center', fontsize=10, color=GREY)
els = [(1.2, 'T'), (2.5, 'N'), (3.8, 'T'), (8.7, 'N'), (10.3, 'N')]
for x, kind in els:
    col = ORANGE if kind == 'T' else BLUE
    ax.add_patch(Ellipse((x, 0), 0.75, 0.42, color=col, zorder=3))
    ax.text(x, -0.48, 'TEAD1' if kind == 'T' else 'no TEAD1', ha='center', fontsize=10, color=col)
    xm, w = (x + 5.6) / 2, abs(5.6 - x)
    ax.add_patch(Arc((xm, 0), w, min(w * .55, 3.2), theta1=0, theta2=180, color=GREY, lw=1.6))
ax.text(1.2, 1.55, 'ΔTEAD1_dist\n(TEAD1 loss here)', ha='center', fontsize=11, color=ORANGE)
ax.text(10.3, 1.55, 'A_nonTEAD1 =\nΣ activity × contact', ha='center', fontsize=11, color=BLUE)
ax.text(3.0, 2.55, 'A_TEAD1 = Σ activity × contact', ha='center', fontsize=11, color=ORANGE)
ax.text(8.3, 2.9, 'HiChIP loop = link + contact weight', ha='center', fontsize=11, color=GREY)
ax.text(6.0, 3.45, 'n distal elements = 5   (Model 2: log(1 + n))', ha='center', fontsize=12, color=DARK, weight='bold')
ax.text(0.3, -1.75, 'element = ATAC ∩ H3K27ac peak, > 2.5 kb from TSS;   outcome ΔRNA = log2 (HCMV / mock) of the gene',
        fontsize=10, color=GREY)
fig.tight_layout(); fig.savefig(OUT / 'new_F2_locus_to_model_terms.png', dpi=220); plt.close(fig)
print('written: new_F4_dose_response.png, backup_F6_distal_vs_promoter.png, new_F2_locus_to_model_terms.png')
