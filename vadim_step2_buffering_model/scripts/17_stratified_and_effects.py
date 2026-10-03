"""Step 2b: (1) stratified comparison at equal distal TEAD1 loss and equal TEAD1 input;
(2) standard interaction displays from the main model: simple slopes, Johnson-Neyman, ECDF."""
from pathlib import Path
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from scipy.stats import ks_2samp
O = Path('/l/users/vadim.gvozdev/molecularka_reproduction_20260922/step2_model')
B, R, GR, INK = '#2F6DB5', '#D9822B', '#9AA0A6', '#333333'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GR})
d = pd.read_csv(O/'model_genes_HiChIP.tsv.gz', sep='\t'); d = d[d.dT_dist.notna()].copy(); st = {}
nzmed = d.loc[d.has_N == 1, 'lA_N'].median()
d['alt'] = np.where(d.has_N == 0, 'none', np.where(d.lA_N <= nzmed, 'low', 'high'))
d['lossQ'] = pd.qcut(d.dT_dist, 4, labels=['Q1 strongest', 'Q2', 'Q3', 'Q4 weakest'])
d['teadT'] = pd.qcut(d.lA_T, 3, labels=['small', 'medium', 'large'])
COL = {'none': GR, 'low': B, 'high': R}
# ---- (1) stratified
cell = d.groupby(['teadT', 'lossQ', 'alt'], observed=True).dRNA.agg(['mean', 'sem', 'count']).reset_index()
cell.to_csv(O/'stratified_cells.tsv', sep='\t', index=False)
fig = plt.figure(figsize=(12, 6.2), dpi=200); gs = fig.add_gridspec(2, 3, height_ratios=[3, 1.1], hspace=0.55)
for j, t in enumerate(['small', 'medium', 'large']):
    a = fig.add_subplot(gs[0, j]); c = cell[cell.teadT == t]
    for k, (g, off) in enumerate([('none', -0.22), ('low', 0), ('high', 0.22)]):
        s = c[c.alt == g]; x = s.lossQ.cat.codes + off
        for xi, (_, r) in zip(x, s.iterrows()):
            al = 1 if r['count'] >= 30 else 0.25
            a.errorbar(xi, r['mean'], yerr=1.96 * r['sem'] if r['count'] > 1 else 0, fmt='o', color=COL[g], alpha=al, ms=5, lw=2)
            a.text(xi, -1.55, f"{int(r['count'])}", ha='center', fontsize=6, color=COL[g], alpha=max(al, 0.6), rotation=90)
    a.axhline(0, color=GR, lw=1); a.set_xticks(range(4), ['Q1\nstrongest', 'Q2', 'Q3', 'Q4\nweakest']); a.set_ylim(-1.65, 0.5)
    a.set_xlabel('distal TEAD1 loss (quartile)'); a.set_title(f'TEAD1 input: {t}', loc='left', fontweight='bold')
    if j == 0: a.set_ylabel('ΔRNA (log2FC), mean ± 95% CI')
h = [plt.Line2D([], [], color=COL[g], marker='o', lw=0, label=l) for g, l in [('none', 'only TEAD1 elements'), ('low', 'few non-TEAD1'), ('high', 'many non-TEAD1')]]
fig.legend(handles=h, loc='upper right', frameon=False, ncol=3, fontsize=8)
# pooled within-cell differences (inverse-variance)
a = fig.add_subplot(gs[1, :]); pooled = {}
for i, g in enumerate(['low', 'high']):
    diffs, ws = [], []
    for (t, q), cc in cell.groupby(['teadT', 'lossQ'], observed=True):
        n0, n1 = cc[cc.alt == 'none'], cc[cc.alt == g]
        if len(n0) and len(n1) and n0['count'].iat[0] >= 10 and n1['count'].iat[0] >= 10:
            v = n0['sem'].iat[0] ** 2 + n1['sem'].iat[0] ** 2; diffs.append(n1['mean'].iat[0] - n0['mean'].iat[0]); ws.append(1 / v)
    diffs, ws = np.array(diffs), np.array(ws); est = (diffs * ws).sum() / ws.sum(); se = ws.sum() ** -0.5
    pooled[g] = {'diff': round(float(est), 3), 'ci': [round(float(est - 1.96 * se), 3), round(float(est + 1.96 * se), 3)], 'cells': int(len(diffs))}
    a.errorbar(est, i, xerr=1.96 * se, fmt='o', color=COL[g], ms=7, lw=2)
    a.text(est + 1.96 * se, i, f"  {est:+.2f} [{est-1.96*se:+.2f}; {est+1.96*se:+.2f}], {len(diffs)} cells", va='center', fontsize=8, color=INK)
a.axvline(0, color=GR, lw=1); a.set_yticks([0, 1], ['few − only TEAD1', 'many − only TEAD1']); a.set_ylim(-0.6, 1.6)
a.set_xlabel('pooled within-stratum difference in ΔRNA (log2FC), inverse-variance weighted, 95% CI')
st['stratified_pooled_vs_TEAD1_only'] = pooled
fig.suptitle('Equal distal TEAD1 loss and equal TEAD1 input: genes with vs without non-TEAD1 elements', x=0.01, ha='left', fontweight='bold')
fig.savefig(O/'step2b_stratified.jpg', pil_kwargs={'quality': 92}, bbox_inches='tight'); plt.close(fig)

# ---- (2) standard displays from the main model
FORM = 'dRNA ~ dT_prom + prom_T + dT_dist + lA_T + lA_N + has_N + dT_dist:lA_N + dA_N + logTPM + prom_ATAC + prom_K27'
CONT = ['dT_prom', 'dT_dist', 'lA_T', 'lA_N', 'dA_N', 'logTPM', 'prom_ATAC', 'prom_K27']
mu = {c: d[c].mean() for c in CONT}; m = d.copy()
for c in CONT: m[c] = m[c] - mu[c]
r = smf.ols(FORM, m).fit(cov_type='HC3'); V = r.cov_params()
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), dpi=200)
# simple slopes
xs = np.linspace(d.dT_dist.quantile(.05), d.dT_dist.quantile(.95), 40)
lv = [('none', 0.0, 0), ('low', d.loc[d.alt == 'low', 'lA_N'].median(), 1), ('high', d.loc[d.alt == 'high', 'lA_N'].median(), 1)]
a = ax[0]
for g, v, hn in lv:
    nd = pd.DataFrame({c: 0.0 for c in CONT}, index=range(len(xs))); nd['dT_dist'] = xs - mu['dT_dist']; nd['lA_N'] = v - mu['lA_N']
    nd['has_N'] = hn; nd['prom_T'] = m.prom_T.mean()
    pr = r.get_prediction(nd).summary_frame(alpha=0.05)
    a.fill_between(xs, pr.mean_ci_lower, pr.mean_ci_upper, color=COL[g], alpha=0.18, lw=0); a.plot(xs, pr['mean'], color=COL[g], lw=2, label={'none': 'no non-TEAD1 input', 'low': 'median of "few"', 'high': 'median of "many"'}[g])
a.axhline(0, color=GR, lw=1); a.set_xlabel('ΔTEAD1 distal (weighted mean LFC)'); a.set_ylabel('predicted ΔRNA, other covariates at mean')
a.legend(frameon=False, fontsize=8); a.set_title('A. Simple slopes (adjusted)', loc='left', fontweight='bold')
# Johnson-Neyman
vv = np.linspace(0, d.lA_N.quantile(.99), 200); z = vv - mu['lA_N']
sl = r.params['dT_dist'] + r.params['dT_dist:lA_N'] * z
se = np.sqrt(V.loc['dT_dist', 'dT_dist'] + z ** 2 * V.loc['dT_dist:lA_N', 'dT_dist:lA_N'] + 2 * z * V.loc['dT_dist', 'dT_dist:lA_N'])
lo, hi = sl - 1.96 * se, sl + 1.96 * se; sig = lo > 0
a = ax[1]; a.fill_between(vv, lo, hi, color=R, alpha=0.18, lw=0); a.plot(vv, sl, color=R, lw=2)
a.axhline(0, color=GR, lw=1)
if sig.any() and not sig.all():
    jn = float(vv[np.argmax(sig)]); a.axvline(jn, color=INK, lw=1, ls='--'); a.text(jn, hi.max(), f' slope > 0 for log(1+A) ≥ {jn:.2f}', fontsize=8, va='top'); st['JN_threshold_lA_N'] = round(jn, 2)
a.set_xlabel('log(1 + A non-TEAD1)'); a.set_ylabel('slope of ΔRNA on ΔTEAD1 distal, 95% CI')
a.set_title('B. Johnson–Neyman: conditional slope', loc='left', fontweight='bold')
st['slope_at_lA_N'] = {f'{q}': round(float(r.params['dT_dist'] + r.params['dT_dist:lA_N'] * (v - mu['lA_N'])), 3) for q, v in [('0', 0), ('median_few', lv[1][1]), ('median_many', lv[2][1])]}
# ECDF, strongest-loss half
s = d[d.dT_dist <= d.dT_dist.median()]; a = ax[2]
for g in ['none', 'low', 'high']:
    x = np.sort(s.loc[s.alt == g, 'dRNA']); a.step(x, np.arange(1, len(x) + 1) / len(x), color=COL[g], lw=2, label=f'{g} (n={len(x):,})')
ks = ks_2samp(s.loc[s.alt == 'high', 'dRNA'], s.loc[s.alt == 'none', 'dRNA']); st['ECDF_strong_loss_KS_high_vs_none_p'] = float(ks.pvalue)
a.set_xlim(-4, 3); a.axvline(0, color=GR, lw=1); a.set_xlabel('ΔRNA (log2FC)'); a.set_ylabel('cumulative fraction of genes'); a.legend(frameon=False, fontsize=8, title='non-TEAD1 input', title_fontsize=8)
a.set_title(f'C. ECDF, strongest-loss half (KS p={ks.pvalue:.1g})', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(O/'step2b_interaction_standard.jpg', pil_kwargs={'quality': 92}); plt.close(fig)
(O/'step2b_stats.json').write_text(json.dumps(st, indent=1)); print(json.dumps(st, indent=1))
print(cell.pivot_table(index=['teadT', 'lossQ'], columns='alt', values='count', observed=True).to_string())
