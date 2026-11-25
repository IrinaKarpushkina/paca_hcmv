#!/usr/bin/env python3
"""Step 14 - summary figure. Run from the step folder after 51_seq_models.py and the local comparison
(results/delta_r2_seq.tsv, results/added_prediction_vs_size.tsv)."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = Path('results'); C = {'cnn_bilstm': '#4C78A8', 'cnn_transformer': '#E45756', 'set': '#54A24B'}
r2 = {'gene context only': 0.3222, 'element-set net (step 13)': 0.3705}
for a in ['cnn_bilstm', 'cnn_transformer']:
    for o in ['true', 'shuffled']:
        t = open(R / f'report_{a}_{o}.txt').read()
        r2[f'{a.replace("cnn_", "CNN+")} {o} order'] = float(t.split('out-of-fold R2 = ')[1].split()[0])
fig, ax = plt.subplots(1, 4, figsize=(21, 5), gridspec_kw=dict(wspace=0.45))
a = ax[0]; cols = ['grey', C['set'], C['cnn_bilstm'], '#9ECAE9', C['cnn_transformer'], '#FF9D98']
a.barh(range(len(r2)), list(r2.values()), color=cols); a.set_yticks(range(len(r2))); a.set_yticklabels(list(r2), fontsize=9)
a.invert_yaxis(); a.set_xlim(0.28, 0.40); a.set_xlabel('out-of-fold R² (HS68, held-out chromosomes)')
for i, v in enumerate(r2.values()): a.text(v + 0.001, i, f'{v:.3f}', va='center', fontsize=8)
a.set_title('A  Order: no gain for the LSTM; the transformer gains\nby locating the TSS-proximal region (see C)', fontsize=10)

b = ax[1]; S = pd.read_csv(R / 'added_prediction_vs_size.tsv', sep='\t'); lab = ['1', '2-3', '4-5', '6-8', '9-12', '13-20', '21+']
for r in S.itertuples():
    col = C['set'] if r.model == 'set' else C[r.model]; ls = '--' if r.variant == 'shuffled' else '-'
    name = 'element-set net (step 13)' if r.model == 'set' else f'{r.model.replace("cnn_", "CNN+")} {r.variant}'
    b.plot(range(len(lab)), [getattr(r, f'med_{l}'.replace('-', '_')) if hasattr(r, f'med_{l}'.replace('-', '_')) else S.loc[r.Index, f'med_{l}'] for l in lab],
           marker='o', ls=ls, color=col, label=name)
b.axhline(0, color='grey', lw=0.8); b.set_xticks(range(len(lab))); b.set_xticklabels(lab)
b.set_xlabel('distal elements per gene (HiChIP, never shown to track models)'); b.set_ylabel('model − gene-context prediction (median)')
b.legend(fontsize=7, loc='lower left'); b.set_title('B  Track models learn that large landscapes fall more\n(weaker than the element-set net)', fontsize=10)

c = ax[2]
for m in ['cnn_bilstm', 'cnn_transformer']:
    A = pd.read_csv(R / f'attribution_{m}_true.tsv', sep='\t')
    c.plot(A.pos_kb, A.abs_attr.rolling(5, center=True, min_periods=1).mean() / A.abs_attr.sum(), color=C[m], label=m.replace('cnn_', 'CNN+'))
c.set_xlabel('position relative to TSS, kb (+ = downstream)'); c.set_ylabel('share of |gradient × input| (smoothed)')
c.legend(fontsize=8); c.set_title('C  Where the models look', fontsize=10)

d = ax[3]
for m in ['cnn_bilstm', 'cnn_transformer']:
    for nm, ls in [('insertion', '-'), ('deletion', '--')]:
        D = pd.read_csv(R / f'insilico_{nm}_{m}_true.tsv.gz', sep='\t'); g = D.groupby(['gene', 'k']).delta.mean().unstack()
        mu = g.mean(); se = g.std() / np.sqrt(len(g))
        d.errorbar(mu.index, mu, yerr=1.96 * se, marker='o', ls=ls, color=C[m], capsize=3, label=f'{m.replace("cnn_", "CNN+")} {nm}')
d.axhline(0, color='grey', lw=0.8); d.set_xscale('log', base=2); d.set_xticks([1, 2, 4, 8]); d.set_xticklabels([1, 2, 4, 8])
d.set_xlabel('k own active bins inserted (copies) / deleted'); d.set_ylabel('change in predicted ΔRNA')
d.legend(fontsize=7); d.set_title('D  In silico edits do NOT reproduce the penalty\n(insertions raise the prediction)', fontsize=10)
fig.suptitle('Step 14. Sequence models on raw genomic tracks (±500 kb, 2 kb bins, 11 channels)', fontsize=12, y=1.03)
fig.savefig(R / 'fig_step14_sequence_models.png', dpi=200, bbox_inches='tight'); print('written')
