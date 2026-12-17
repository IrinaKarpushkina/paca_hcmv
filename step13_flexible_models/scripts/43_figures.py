#!/usr/bin/env python3
"""Step 13 - summary figure from results of 41_gbm.py and 42_set_model.py. Run from the step folder:
python3 scripts/43_figures.py"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = Path('results'); I = Path('inputs')
G = pd.read_csv(I / 'genes.tsv.gz', sep='\t')
DR = pd.read_csv(R / 'delta_r2.tsv', sep='\t'); HC = pd.read_csv(R / 'h1_contrast_on_predictions.tsv', sep='\t')
SV = pd.read_csv(R / 'shap_group_sums_per_gene.tsv.gz', sep='\t')
C = {'ols': '#4C78A8', 'gbm': '#E45756', 'obs': '#222222', 'set': '#54A24B'}
OUTL = {'dRNA': 'HS68 48 h', 'mle_total_72h': 'NHDF total 72 h', 'mle_total_96h': 'NHDF total 96 h',
        'mle_TT_72h': 'NHDF TT-seq 72 h', 'mle_TT_96h': 'NHDF TT-seq 96 h'}
fig, ax = plt.subplots(1, 4, figsize=(20, 5), gridspec_kw=dict(wspace=0.6))

# A: unique contribution of landscape size beyond a size-free description of the landscape
a = ax[0]; d = DR[DR.comparison == 'size beyond size-free landscape']
for j, m in enumerate(['ols', 'gbm']):
    s = d[d.model == m].set_index('outcome').loc[list(OUTL)]
    y = np.arange(len(OUTL)) + (0.15 if m == 'ols' else -0.15)
    a.errorbar(s.dR2, y, xerr=[s.dR2 - s.lo, s.hi - s.dR2], fmt='o', color=C[m], capsize=3, label={'ols': 'linear (OLS)', 'gbm': 'gradient boosting'}[m])
a.axvline(0, color='grey', lw=0.8); a.set_yticks(range(len(OUTL))); a.set_yticklabels(list(OUTL.values()))
a.invert_yaxis(); a.set_xlabel('out-of-sample ΔR² (held-out chromosomes)')
a.set_title('A  Landscape size adds information\nbeyond what the elements are', fontsize=10); a.legend(fontsize=8, loc='upper right')

# B: SHAP of size features vs number of elements, with observed dRNA
b = ax[1]; df = SV.merge(G[['gene_id', 'n_all', 'dRNA']], on='gene_id')
bins = [0, 1, 2, 3, 5, 8, 12, 20, 100]; lab = ['1', '2', '3', '4-5', '6-8', '9-12', '13-20', '21+']
df['nb'] = pd.cut(df.n_all, bins, labels=lab)
q = df.groupby('nb', observed=True).SIZE.quantile([0.25, 0.5, 0.75]).unstack()
o = df.groupby('nb', observed=True).dRNA.median()
x = np.arange(len(q))
b.fill_between(x, q[0.25], q[0.75], color=C['gbm'], alpha=0.2)
b.plot(x, q[0.5], 'o-', color=C['gbm'], label='GBM: SHAP of size features (median, IQR;\nrelative to mean prediction)')
b.plot(x, o, 's--', color=C['obs'], label='observed ΔRNA (median)')
b.axhline(0, color='grey', lw=0.8); b.set_xticks(x); b.set_xticklabels(lab); b.set_xlabel('distal elements per gene')
b.set_ylabel('log2FC (HCMV / mock)'); b.legend(fontsize=8, loc='lower left')
b.set_title('B  Boosting learns the same convex penalty\n(no linear form imposed)', fontsize=10)

# C: H1 contrast on out-of-fold predictions
c = ax[2]
rows = [('observed', HC[HC.what == 'observed dRNA'].iloc[0], C['obs'])]
for sn, lb in [('S0_no_landscape', 'no landscape'), ('S_comp_sizefree', 'size-free landscape'), ('S_size_only', 'landscape size'), ('S_full', 'full')]:
    for m in ['ols', 'gbm']:
        rows.append((f'{lb} ({m.upper() if m=="ols" else "GBM"})', HC[(HC.set == sn) & (HC.model == m)].iloc[0], C[m]))
setp = R / 'set_model_h1.tsv'
if setp.exists():
    S = pd.read_csv(setp, sep='\t')
    for r in S.itertuples(): rows.append((f'set net: {r.variant}', pd.Series(dict(beta=r.beta, lo=r.lo, hi=r.hi)), C['set']))
for i, (lb, r, col) in enumerate(rows):
    c.errorbar(r.beta, i, xerr=[[r.beta - r.lo], [r.hi - r.beta]], fmt='o', color=col, capsize=3)
c.set_yticks(range(len(rows))); c.set_yticklabels([r[0] for r in rows], fontsize=8); c.invert_yaxis()
c.axvline(0, color='grey', lw=0.8); c.set_xlabel('manyAlt − TEAD1-only (small TEAD1 share)')
c.set_title('C  H1 gap on out-of-fold predictions:\nrecovered best by size features (OLS, GBM)', fontsize=10)

# D: element-set network, within-gene dose counterfactual
dd = ax[3]; p = R / 'counterfactual_dose_within_gene.tsv.gz'
if p.exists():
    D = pd.read_csv(p, sep='\t'); g = D.groupby(['gene', 'k']).pred.mean().unstack(); rel = g.sub(g[1], axis=0)
    ks = list(rel.columns); qq = rel.quantile([0.25, 0.5, 0.75])
    dd.fill_between(ks, qq.loc[0.25], qq.loc[0.75], color=C['set'], alpha=0.2)
    dd.plot(ks, qq.loc[0.5], 'o-', color=C['set'], label=f'median, IQR ({len(rel)} held-out genes)')
    dd.plot(ks, rel.mean(), 's--', color=C['set'], alpha=0.6, label='mean')
    dd.axhline(0, color='grey', lw=0.8); dd.set_xscale('log', base=2); dd.set_xticks(ks); dd.set_xticklabels(ks)
    dd.set_xlabel('k of the gene\'s own elements kept (random)'); dd.set_ylabel('predicted ΔRNA relative to k = 1')
    dd.legend(fontsize=8, loc='lower left')
dd.set_title('D  Element-set network: more of the same\ngene\'s inputs → lower prediction', fontsize=10)
fig.suptitle('Step 13. Flexible models recover the landscape-size effect found by the linear model', fontsize=12, y=1.02)
fig.savefig(R / 'fig_step13_flexible_models.png', dpi=200, bbox_inches='tight'); print('written')
