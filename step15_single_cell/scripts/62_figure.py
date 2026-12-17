#!/usr/bin/env python3
"""Step 15 figure (run from the step folder)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
T = pd.read_csv('results/penalty_by_load.tsv', sep='\t'); T = T[T.spec == 'model2']
D = pd.read_csv('results/gene_responses_by_load.tsv.gz', sep='\t')
order = ['bystander', 'load_1', 'load_2', 'load_3', 'load_4', 'load_5']; T = T.set_index('group').loc[order]
lab = [f'{g}\n(vf {v:.3f})' for g, v in zip(['bystanders'] + [f'load {k}' for k in range(1, 6)], T.vf_median)]
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8), gridspec_kw=dict(wspace=0.35))
a = ax[0]; x = np.arange(len(order))
a.errorbar(x, T.beta_size, yerr=[T.beta_size - T.lo, T.hi - T.beta_size], fmt='o-', color='#E45756', capsize=3)
a.axhline(0, color='grey', lw=0.8); a.set_xticks(x); a.set_xticklabels(lab, fontsize=8)
a.set_ylabel('β of log(1 + n distal elements)\n(model 2, HC3 95% CI)'); a.set_title('A  Size penalty grows with the viral load of the cell (P1, P2)', fontsize=10)
b = ax[1]; b.bar(x, T.Q4_minus_Q1, color=['#BBBBBB'] + ['#E45756'] * 5)
b.axhline(0, color='grey', lw=0.8); b.set_xticks(x); b.set_xticklabels(lab, fontsize=8)
b.set_ylabel('median response Q4 − Q1 (log2)'); b.set_title('B  Largest vs smallest distal input (P4)', fontsize=10)
c = ax[2]; dec = pd.qcut(D.l_cc_tot.rank(method='first'), 10, labels=False) + 1
for g, col in [('bystander', '#BBBBBB'), ('load_2', '#F4A6A0'), ('load_5', '#E45756')]:
    m = D.groupby(dec)[f'r_{g}'].median(); c.plot(m.index, m - m.iloc[0], 'o-', color=col, label=g.replace('_', ' '))
c.axhline(0, color='grey', lw=0.8); c.set_xticks(range(1, 11)); c.set_xlabel('decile of total distal contact (HS68)')
c.set_ylabel('median response relative to decile 1'); c.legend(fontsize=8); c.set_title('C  Threshold shape (P3)', fontsize=10)
fig.suptitle('Step 15. Single-cell HFF (GSM5029518): landscape-size penalty vs viral load (pre-registered test)', fontsize=12, y=1.03)
fig.savefig('results/fig_step15_single_cell.png', dpi=200, bbox_inches='tight'); print('written')
