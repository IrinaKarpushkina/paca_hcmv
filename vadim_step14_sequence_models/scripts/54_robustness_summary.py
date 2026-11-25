#!/usr/bin/env python3
"""Step 14b summary: tables + figure from results/robustness (output of 53_robustness.py). Run from the step folder."""
import json, glob
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = Path('results/robustness'); OUT = Path('results')
res = pd.DataFrame([json.load(open(f)) for f in sorted(glob.glob(str(R / 'res_*.json')))])
res['R2_seed_sd'] = res.R2_seed_sd.round(4)
res.drop(columns=['R2_seeds']).to_csv(OUT / 'robustness_all.tsv', sep='\t', index=False)
rep = open(OUT / 'report_robustness.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); rep.write(s + '\n')

def oof(t, a, m, w):
    return pd.read_csv(R / f'oof_{t}__{a}__{m}__w{w}.tsv.gz', sep='\t')
rng = np.random.default_rng(5)
def dboot(da, db):
    y = da.y.values; pa, pb = da.pred.values, db.pred.values; idx = np.flatnonzero(np.isfinite(y))
    f = lambda i: (1 - ((y[i] - pa[i]) ** 2).sum() / ((y[i] - y[i].mean()) ** 2).sum()) - (1 - ((y[i] - pb[i]) ** 2).sum() / ((y[i] - y[i].mean()) ** 2).sum())
    bs = [f(rng.choice(idx, len(idx))) for _ in range(1000)]
    return f(idx), np.percentile(bs, 2.5), np.percentile(bs, 97.5)

log('1. Synthetic positive controls (attainable R2 = 0.10): out-of-fold R2 [seed sd]; r with planted effect')
S = res[res.target != 'real'].pivot_table(index=['target', 'arch'], columns='mode', values=['R2', 'r_with_effect'])
log(S.round(3).to_string())
log('\n2. Real dRNA, +-500 kb: R2 by presentation mode; dR2 vs true order with 95% paired bootstrap CI')
rows = []
for a in ['cnn_bilstm', 'cnn_transformer']:
    t = oof('real', a, 'true', 500)
    for m in ['true', 'shuffled', 'distal20', 'distal50', 'shuffled_pos']:
        r = res[(res.target == 'real') & (res.arch == a) & (res['mode'] == m) & (res.window_kb == 500)].iloc[0]
        d = dboot(oof('real', a, m, 500), t) if m != 'true' else (0, 0, 0)
        rows.append(dict(arch=a, mode=m, R2=r.R2, seed_sd=r.R2_seed_sd, dR2_vs_true=d[0], lo=d[1], hi=d[2]))
RM = pd.DataFrame(rows); RM.to_csv(OUT / 'robustness_real_modes.tsv', sep='\t', index=False); log(RM.round(4).to_string(index=False))
log('\n3. Window scan (real dRNA, true order)')
W = res[(res.target == 'real') & (res['mode'] == 'true')].sort_values(['arch', 'window_kb'])[['arch', 'window_kb', 'R2', 'R2_seed_sd']]
W.to_csv(OUT / 'robustness_window_scan.tsv', sep='\t', index=False); log(W.round(4).to_string(index=False))
log('\n4. In silico insertion / deletion of own HiChIP-linked active bins (true order, +-500 kb)')
IS = []
for t in ['syn_count', 'real']:
    for a in ['cnn_bilstm', 'cnn_transformer']:
        for nm in ['insertion', 'deletion']:
            p = R / f'insilico_{nm}_{t}__{a}__true__w500.tsv.gz'
            if not p.exists(): continue
            g = pd.read_csv(p, sep='\t').groupby(['gene', 'k']).delta.mean().unstack()
            for k in g.columns:
                IS.append(dict(target=t, arch=a, edit=nm, k=k, mean=g[k].mean(), se=g[k].std() / np.sqrt(len(g)), share_neg=(g[k] < 0).mean(), n=len(g)))
IS = pd.DataFrame(IS); IS.to_csv(OUT / 'robustness_insilico.tsv', sep='\t', index=False); log(IS.round(4).to_string(index=False))

fig, ax = plt.subplots(1, 4, figsize=(22, 5), gridspec_kw=dict(wspace=0.75))
C = {'cnn_bilstm': '#4C78A8', 'cnn_transformer': '#E45756'}
a = ax[0]; modes = ['true', 'shuffled', 'shuffled_pos']; tg = ['syn_order', 'syn_dist', 'syn_count']
x = np.arange(len(tg)); wdt = 0.13
for j, (ar, m) in enumerate([(ar, m) for ar in C for m in modes]):
    v = [res[(res.target == t) & (res.arch == ar) & (res['mode'] == m)].R2.mean() for t in tg]
    a.bar(x + (j - 2.5) * wdt, v, wdt, color=C[ar], alpha={'true': 1, 'shuffled': 0.35, 'shuffled_pos': 0.65}[m],
          label=f'{ar.replace("cnn_", "CNN+")} {m}')
a.axhline(0.10, color='k', ls=':', lw=1); a.text(-0.4, 0.102, 'attainable', fontsize=8)
a.set_xticks(x); a.set_xticklabels(['needs\nORDER', 'needs\nPOSITION', 'needs\nCOUNT only']); a.set_ylabel('out-of-fold R² (synthetic)')
a.set_ylim(0, 0.13); a.legend(fontsize=7, ncol=2, loc='upper left'); a.set_title('A  Positive controls: can each model see a planted effect?', fontsize=10)
b = ax[1]
for i, ar in enumerate(C):
    d = RM[RM.arch == ar]
    b.errorbar(d.dR2_vs_true, np.arange(5) + (0.15 if i else -0.15), xerr=[d.dR2_vs_true - d.lo, d.hi - d.dR2_vs_true],
               fmt='o', color=C[ar], capsize=3, label=ar.replace('cnn_', 'CNN+'))
b.axvline(0, color='grey', lw=0.8); b.set_yticks(range(5)); b.set_yticklabels(['true (ref)', 'all shuffled', 'shuffled beyond 20 kb', 'shuffled beyond 50 kb', 'shuffled + position channel'])
b.invert_yaxis(); b.set_xlabel('ΔR² vs true order (real ΔRNA)'); b.legend(fontsize=8); b.set_title('B  Which part of the order matters?', fontsize=10)
c = ax[2]
for ar in C:
    d = W[W.arch == ar]; c.errorbar(d.window_kb, d.R2, yerr=d.R2_seed_sd, marker='o', color=C[ar], capsize=3, label=ar.replace('cnn_', 'CNN+'))
c.set_xscale('log'); c.set_xticks([50, 100, 200, 500]); c.set_xticklabels(['±50', '±100', '±200', '±500'])
c.set_xlabel('window around TSS, kb'); c.set_ylabel('out-of-fold R² (real ΔRNA)'); c.legend(fontsize=8)
c.set_title('C  Does a longer window dilute the signal?', fontsize=10)
d_ = ax[3]
for (t, ar), g in IS[IS.edit == 'insertion'].groupby(['target', 'arch']):
    d_.errorbar(g.k, g['mean'], yerr=1.96 * g.se, marker='o', color=C[ar], ls='-' if t == 'syn_count' else '--', capsize=3,
                label=f'{ar.replace("cnn_", "CNN+")} — {"synthetic count (planted: positive)" if t == "syn_count" else "real ΔRNA"}')
d_.axhline(0, color='grey', lw=0.8); d_.set_xscale('log', base=2); d_.set_xticks([1, 2, 4, 8]); d_.set_xticklabels([1, 2, 4, 8])
d_.set_xlabel('k copies of own linked active bins inserted'); d_.set_ylabel('change in prediction'); d_.legend(fontsize=7)
d_.set_title('D  Does the insertion test work when the answer is known?', fontsize=10)
fig.suptitle('Step 14b. Robustness of the sequence-model conclusions', fontsize=12, y=1.03)
fig.savefig(OUT / 'fig_step14b_robustness.png', dpi=200, bbox_inches='tight'); print('figure written')
