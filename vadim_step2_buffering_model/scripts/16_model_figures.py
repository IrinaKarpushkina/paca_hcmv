"""Figures for step 2 (buffering model)."""
from pathlib import Path
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
O = Path('/l/users/vadim.gvozdev/molecularka_reproduction_20260922/step2_model'); S1 = O.parent/'step1_landscape'
st = json.loads((O/'step2_stats.json').read_text())
B, R, GR, INK, C3 = '#2F6DB5', '#D9822B', '#9AA0A6', '#333333', '#6B4FA0'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GR})
fig, ax = plt.subplots(2, 2, figsize=(11, 8), dpi=200)
# A coefficients, main model
t = pd.read_csv(O/'model_main_HiChIP.tsv', sep='\t', index_col=0).drop('Intercept')
lab = {'dT_prom': 'ΔTEAD1 promoter', 'prom_T': 'TEAD1 peak at promoter', 'dT_dist': 'ΔTEAD1 distal (weighted)',
       'lA_T': 'log(1+A TEAD1)', 'lA_N': 'log(1+A non-TEAD1)', 'has_N': 'has non-TEAD1 element',
       'dT_dist:lA_N': 'ΔTEAD1 distal × log(1+A non-TEAD1)', 'dA_N': 'Δactivity non-TEAD1', 'logTPM': 'log2 TPM UI',
       'prom_ATAC': 'promoter ATAC (UI)', 'prom_K27': 'promoter H3K27ac (UI)'}
t = t.iloc[::-1]; y = np.arange(len(t)); a = ax[0, 0]
col = [R if i == 'dT_dist:lA_N' else B for i in t.index]
a.errorbar(t.beta, y, xerr=[t.beta - t.ci_low, t.ci_high - t.beta], fmt='none', ecolor=col, lw=2)
a.scatter(t.beta, y, c=col, s=30, zorder=3); a.axvline(0, color=GR, lw=1)
a.set_yticks(y, [lab.get(i, i) + ('  *' if p < 0.05 else '') for i, p in zip(t.index, t.p)])
m = st['model_main_HiChIP']; a.set_xlabel('β (95% CI, HC3); * p < 0.05')
a.set_title(f"A. Main model, HiChIP (N={m['N']:,}, R²={m['R2']:.2f})", loc='left', fontweight='bold')
# B interaction view
d = pd.read_csv(O/'model_genes_HiChIP.tsv.gz', sep='\t'); d = d[d.dT_dist.notna()]
nz = d[d.has_N == 1]; q = nz.lA_N.quantile([1/3, 2/3]).values
grp = np.where(d.has_N == 0, 'none', np.where(d.lA_N <= q[0], 'low', np.where(d.lA_N <= q[1], 'mid', 'high')))
a = ax[0, 1]
for gname, c in [('none', GR), ('low', B), ('high', R)]:
    s = d[grp == gname]; bins = np.quantile(s.dT_dist, np.linspace(0, 1, 9)); idx = np.clip(np.digitize(s.dT_dist, bins[1:-1]), 0, 7)
    mx = s.groupby(idx).dT_dist.median(); my = s.groupby(idx).dRNA.mean(); se = s.groupby(idx).dRNA.sem()
    a.errorbar(mx, my, yerr=1.96 * se, color=c, marker='o', ms=4, lw=2, capsize=0, label=f'non-TEAD1 input: {gname} (n={len(s):,})')
    k = np.polyfit(s.dT_dist, s.dRNA, 1); xs = np.linspace(s.dT_dist.quantile(.02), s.dT_dist.quantile(.98), 2); a.plot(xs, np.polyval(k, xs), color=c, lw=1, ls='--')
a.axhline(0, color=GR, lw=1); a.axvline(0, color=GR, lw=1)
a.set_xlabel('ΔTEAD1 distal (weighted mean LFC)'); a.set_ylabel('ΔRNA (log2FC), bin mean ± 95% CI'); a.legend(frameon=False, fontsize=8)
a.set_title('B. ΔRNA vs distal TEAD1 loss', loc='left', fontweight='bold')
# C interaction across models
a = ax[1, 0]; keys = [('model_main_HiChIP', 'main (HiChIP)'), ('model_mixed_only_HiChIP', 'mixed only'), ('model_window100kb', 'window ±100 kb')]
for i, (k, n) in enumerate(keys):
    tt = pd.read_csv(O/f'{k}.tsv', sep='\t', index_col=0).loc['dT_dist:lA_N']
    a.errorbar(tt.beta, i, xerr=[[tt.beta - tt.ci_low], [tt.ci_high - tt.beta]], fmt='o', color=R, lw=2, ms=6)
    a.text(tt.ci_high, i, f"  p={tt.p:.2g}, N={st[k]['N']:,}", va='center', color=INK)
a.axvline(0, color=GR, lw=1); a.set_yticks(range(3), [n for _, n in keys]); a.set_ylim(-0.6, 2.6)
a.set_xlabel('β interaction ΔTEAD1 distal × log(1+A non-TEAD1), 95% CI')
a.set_title('C. Buffering term across models', loc='left', fontweight='bold')
# D control group
g = pd.read_csv(S1/'gene_landscape.tsv.gz', sep='\t'); a = ax[1, 1]
dd = d[['gene_id', 'dRNA']]; allr = pd.read_csv(O/'model_genes_HiChIP.tsv.gz', sep='\t')
c = st['control_nonTEAD1_only']
ctrl_ids = set(g[(g.n_distal_HiChIP > 0) & (g.n_TEAD1_HiChIP == 0)].gene_id)
from pathlib import Path as _P
vals = [allr[allr.gene_id.isin(ctrl_ids)].dRNA, allr[~allr.gene_id.isin(ctrl_ids)].dRNA]
bp = a.boxplot(vals, tick_labels=[f"non-TEAD1 only\n(n={len(vals[0]):,})", f"with TEAD1 element\n(n={len(vals[1]):,})"], widths=0.5, showfliers=False, patch_artist=True)
for p_, cc in zip(bp['boxes'], [GR, R]): p_.set_facecolor(cc); p_.set_alpha(0.6)
a.axhline(0, color=GR, lw=1); a.set_ylabel('ΔRNA (log2FC)'); a.set_xlabel(f"Mann–Whitney p = {c['MWU_p']:.2g}")
a.set_title('D. Control: genes without distal TEAD1', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(O/'step2_buffering_model.jpg', pil_kwargs={'quality': 92}); print('figure saved')
