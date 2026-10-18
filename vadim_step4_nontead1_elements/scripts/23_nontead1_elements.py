#!/usr/bin/env python3
"""Step 23 — why do active distal elements WITHOUT TEAD1 lose activity after HCMV infection? (H1.8)

HS68, 48 hpi, element level. Three candidate explanations (CONTEXT_HANDOFF.md, section 6):
  V1 "second hit"   — infection independently switches off another factor; predicts non-TEAD motifs
                      enriched in falling elements and no dependence on TEAD1 loss nearby.
  V2 "hidden TEAD"  — 'no TEAD1 peak' != 'no TEAD'; sub-threshold TEAD1, other TEADs, or the hub
                      collapsing with its TEAD1 elements; predicts: more sub-threshold TEAD1 signal ->
                      larger fall; larger fall when the hub/neighbourhood loses more TEAD1; TEAD motif.
  V3 "echo"         — H3K27ac follows the drop in transcription; predicts H3K27ac falls with stable
                      ATAC, and the element change tracks the linked gene's dRNA equally whether or not
                      the gene is TEAD1-regulated.

Inputs (repository paths):
  vadim_step1_distal_landscape/results/{distal_elements_UI,element_gene_links}.tsv.gz
  vadim_step2_buffering_model/results/{element_changes,model_genes_HiChIP,gene_groups_for_H2}.tsv.gz
Changes are the authors' DiffBind LFCs (ATAC supp2 HFF sheet; TEAD1/H3K27ac supp8);
dAct = (dATAC + dK27)/2. H3K27ac falls almost everywhere (median ~ -1), so comparisons are relative.
"""
import os, json
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu, spearmanr

R = Path(os.environ.get('REPO', '.'))
OUT = Path(os.environ.get('OUT', R / 'vadim_step4_nontead1_elements' / 'results'))
OUT.mkdir(parents=True, exist_ok=True)
LOG = []
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.append(s)

s1 = R / 'vadim_step1_distal_landscape' / 'results'
s2 = R / 'vadim_step2_buffering_model' / 'results'
E = pd.read_csv(s1 / 'distal_elements_UI.tsv.gz', sep='\t')
CH = pd.read_csv(s2 / 'element_changes.tsv.gz', sep='\t')
L = pd.read_csv(s1 / 'element_gene_links.tsv.gz', sep='\t')
L = L[L.link == 'HiChIP']
G = pd.read_csv(s2 / 'model_genes_HiChIP.tsv.gz', sep='\t')
H = pd.read_csv(s2 / 'gene_groups_for_H2.tsv.gz', sep='\t')[['gene_id', 'T', 'alt', 'group_H2', 'cls']]
G = G.merge(H, on='gene_id', how='left')
G['gcat'] = np.select([~G.TEAD1_distal_gene, G.group_H2 == 'smallTEAD1_manyAlt'],
                      ['noTEAD1_gene', 'smallT_manyAlt'], 'other_TEAD1_gene')

A = E[E.active].merge(CH.drop(columns='TEAD1_peak'), on='element_id')
LL = L.merge(G[['gene_id', 'dRNA', 'dT_dist', 'gcat', 'cls']], on='gene_id', how='inner')
LL['w'] = LL.abc_fraction.fillna(0) + 1e-9
LL['w_dRNA'] = LL.w * LL.dRNA
agg = LL.groupby('element_id').agg(n_genes=('gene_id', 'size'), wsum=('w', 'sum'), wdr=('w_dRNA', 'sum'),
                                   hub_dT=('dT_dist', 'mean'),
                                   any_smallMany=('gcat', lambda s: (s == 'smallT_manyAlt').any()),
                                   any_TEAD1gene=('gcat', lambda s: (s != 'noTEAD1_gene').any()),
                                   any_cls=('cls', lambda s: (s == 1).any()))
agg['gene_dRNA'] = agg.wdr / agg.wsum
X = A.merge(agg.drop(columns=['wsum', 'wdr']).reset_index(), on='element_id', how='left')
X['linked'] = X.n_genes.notna()
X['ecat'] = np.select([X.TEAD1_peak, ~X.linked, X.any_smallMany.fillna(False).astype(bool),
                       X.any_TEAD1gene.fillna(False).astype(bool)],
                      ['TEAD1_element', 'nonT_unlinked', 'nonT_of_smallT_manyAlt', 'nonT_of_other_TEAD1_genes'],
                      'nonT_of_noTEAD1_genes')
X['logATAC'] = np.log2(X.ATAC_signal + 1e-3); X['logK27'] = np.log2(X.H3K27ac_signal + 1e-3)
X['logTEAD1'] = np.log2(X.TEAD1_signal + 1e-3); X['logCTCF'] = np.log2(X.CTCF_signal + 1e-3)

# ------------------------------------------------------------------ A. description
order = ['TEAD1_element', 'nonT_of_smallT_manyAlt', 'nonT_of_other_TEAD1_genes', 'nonT_of_noTEAD1_genes', 'nonT_unlinked']
tab = X.groupby('ecat').agg(n=('element_id', 'size'), dATAC=('dATAC', 'median'), dK27=('dK27', 'median'),
                            dAct=('dAct', 'median'), gene_dRNA=('gene_dRNA', 'median'),
                            TEAD1_signal_UI=('TEAD1_signal', 'median'), ATAC_UI=('ATAC_signal', 'median'),
                            K27_UI=('H3K27ac_signal', 'median')).reindex(order)
tab.to_csv(OUT / 'A_element_categories.tsv', sep='\t')
log('A. Active distal elements by context (medians of DiffBind LFC; H3K27ac falls globally):')
log(tab.round(3).to_string())

(OUT / 'report.txt').write_text('\n'.join(LOG) + '\n')
X.to_csv(OUT / 'elements_annotated.tsv.gz', sep='\t', index=False, compression='gzip')

# ------------------------------------------------------------------ B/C. what tracks the change of linked non-TEAD1 elements
N = X[(~X.TEAD1_peak) & X.linked].copy()
N['hub_dT'] = N.hub_dT  # mean distal TEAD1 loss of the linked genes (NaN if none of them has TEAD1 elements)
N['has_hubT'] = N.hub_dT.notna().astype(int)
N['hub_dT0'] = N.hub_dT.fillna(0)
log(f'\nB/C. Linked non-TEAD1 elements: {len(N)} (with a TEAD1 hub: {int(N.has_hubT.sum())})')
rows = []
for y in ('dATAC', 'dK27', 'dAct'):
    d = N.dropna(subset=[y, 'gene_dRNA'])
    m = smf.ols(f'{y} ~ gene_dRNA + has_hubT + hub_dT0 + logATAC + logK27 + logTEAD1 + CTCF_peak', data=d).fit(cov_type='HC3')
    for term in ('gene_dRNA', 'hub_dT0', 'has_hubT', 'logTEAD1'):
        rows.append(dict(outcome=y, term=term, beta=m.params[term], lo=m.conf_int().loc[term, 0],
                         hi=m.conf_int().loc[term, 1], p=m.pvalues[term], n=int(m.nobs)))
BC = pd.DataFrame(rows); BC.to_csv(OUT / 'BC_element_models.tsv', sep='\t', index=False)
log('Element change ~ linked-gene dRNA + hub TEAD1 loss + (has TEAD1 hub) + UI ATAC/H3K27ac/TEAD1 signal + CTCF (HC3):')
log(BC.assign(beta=BC.beta.round(3), lo=BC.lo.round(3), hi=BC.hi.round(3), p=BC.p.map(lambda v: f'{v:.1e}')).to_string(index=False))

# V3 echo test: does the element follow its gene's RNA equally without TEAD1 in the hub?
rows = []
for y in ('dATAC', 'dK27'):
    for nm, sub in (('TEAD1 hub', N[N.has_hubT == 1]), ('no TEAD1 in hub (genes w/o TEAD1)', N[N.has_hubT == 0])):
        d = sub.dropna(subset=[y, 'gene_dRNA'])
        m = smf.ols(f'{y} ~ gene_dRNA + logATAC + logK27', data=d).fit(cov_type='HC3')
        rows.append(dict(outcome=y, subset=nm, n=int(m.nobs), slope_on_dRNA=m.params['gene_dRNA'],
                         lo=m.conf_int().loc['gene_dRNA', 0], hi=m.conf_int().loc['gene_dRNA', 1], p=m.pvalues['gene_dRNA']))
V3 = pd.DataFrame(rows); V3.to_csv(OUT / 'V3_echo_slopes.tsv', sep='\t', index=False)
log('\nV3 (echo): slope of element change on linked-gene dRNA, by hub type:')
log(V3.round(3).to_string(index=False))

# V2 hidden TEAD: sub-threshold TEAD1 signal (UI) among non-TEAD1 elements, deciles
allN = X[~X.TEAD1_peak].copy()
allN['TEAD1_dec'] = pd.qcut(allN.TEAD1_signal.rank(method='first'), 10, labels=False) + 1
dec = allN.groupby('TEAD1_dec').agg(TEAD1_signal=('TEAD1_signal', 'median'), dATAC=('dATAC', 'median'),
                                    dK27=('dK27', 'median'), dAct=('dAct', 'median'), n=('element_id', 'size'))
dec.to_csv(OUT / 'V2_subthreshold_TEAD1_deciles.tsv', sep='\t')
rho = {y: spearmanr(allN.TEAD1_signal, allN[y], nan_policy='omit') for y in ('dATAC', 'dK27', 'dAct')}
mpart = smf.ols('dAct ~ logTEAD1 + logATAC + logK27 + CTCF_peak', data=allN).fit(cov_type='HC3')
log('\nV2a (sub-threshold TEAD1): all active non-TEAD1 elements by decile of UI TEAD1 ChIP signal:')
log(dec.round(3).to_string())
log('  Spearman with TEAD1 signal: ' + ', '.join(f'{k} rho={v.statistic:+.3f} p={v.pvalue:.1e}' for k, v in rho.items()))
log(f'  dAct ~ logTEAD1 + logATAC + logK27 + CTCF: beta(logTEAD1) = {mpart.params["logTEAD1"]:+.3f} '
    f'[{mpart.conf_int().loc["logTEAD1",0]:+.3f}; {mpart.conf_int().loc["logTEAD1",1]:+.3f}], p = {mpart.pvalues["logTEAD1"]:.1e}')
# negative control: is any ChIP background predictive? CTCF signal at the same elements
for form in ('dAct ~ logCTCF + logATAC + logK27', 'dAct ~ logTEAD1 + logCTCF + logATAC + logK27'):
    mc = smf.ols(form, data=allN[~allN.CTCF_peak]).fit(cov_type='HC3')
    log(f'  control (non-CTCF-peak elements) {form}: ' + ', '.join(
        f'{t} {mc.params[t]:+.3f} [{mc.conf_int().loc[t,0]:+.3f}; {mc.conf_int().loc[t,1]:+.3f}]' for t in ('logTEAD1', 'logCTCF') if t in mc.params))
ctc = allN[~allN.CTCF_peak].copy()
ctc['CTCF_dec'] = pd.qcut(ctc.CTCF_signal.rank(method='first'), 10, labels=False) + 1
log('  dAct median by CTCF-signal decile (control): ' + ', '.join(f'{v:+.2f}' for v in ctc.groupby('CTCF_dec').dAct.median()))

# V2 neighbourhood: nearest TEAD1 element (linear genome) and its TEAD1 loss
T = X[X.TEAD1_peak][['chr', 'start', 'end', 'dT']].copy(); T['mid'] = (T.start + T.end) // 2
allN['mid'] = (allN.start + allN.end) // 2
near_d, near_dT = [], []
for ch, sub in allN.groupby('chr'):
    t = T[T.chr == ch].sort_values('mid'); tm = t.mid.values; tdt = t.dT.values
    if len(tm) == 0:
        near_d += [np.nan] * len(sub); near_dT += [np.nan] * len(sub); continue
    idx = np.searchsorted(tm, sub.mid.values)
    for i, m in zip(idx, sub.mid.values):
        cand = [j for j in (i - 1, i) if 0 <= j < len(tm)]
        j = min(cand, key=lambda k: abs(tm[k] - m)); near_d.append(abs(tm[j] - m)); near_dT.append(tdt[j])
allN = allN.sort_values('chr', kind='stable')
order_idx = np.concatenate([allN[allN.chr == ch].index.values for ch in allN.chr.unique()])
allN.loc[order_idx, 'near_dist'] = near_d; allN.loc[order_idx, 'near_dT'] = near_dT
allN['near_bin'] = pd.cut(allN.near_dist, [0, 5e3, 20e3, 100e3, 1e9], labels=['<5kb', '5-20kb', '20-100kb', '>100kb'])
allN['near_loss'] = pd.cut(allN.near_dT, [-10, -1.5, -0.75, 10], labels=['strong', 'medium', 'weak'])
nb = allN.pivot_table(index='near_bin', columns='near_loss', values='dAct', aggfunc='median', observed=False)
nbn = allN.pivot_table(index='near_bin', columns='near_loss', values='dAct', aggfunc='size', observed=False)
nb.to_csv(OUT / 'V2_neighbourhood_dAct.tsv', sep='\t')
mnb = smf.ols('dAct ~ near_dT * C(near_bin) + logTEAD1 + logATAC + logK27 + CTCF_peak', data=allN.dropna(subset=['near_dT'])).fit(cov_type='HC3')
log('\nV2b (neighbourhood): median dAct of non-TEAD1 elements by distance to nearest TEAD1 element × its TEAD1 loss:')
log(nb.round(3).to_string()); log('  n per cell:'); log(nbn.to_string())
for k in [t for t in mnb.params.index if t.startswith('near_dT')]:
    log(f'  {k}: {mnb.params[k]:+.3f} p={mnb.pvalues[k]:.1e}')

(OUT / 'report.txt').write_text('\n'.join(LOG) + '\n')
X.to_csv(OUT / 'elements_annotated.tsv.gz', sep='\t', index=False, compression='gzip')
allN.to_csv(OUT / 'nonTEAD1_elements.tsv.gz', sep='\t', index=False, compression='gzip')

# ------------------------------------------------------------------ figure
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 13, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(1, 2, figsize=(13, 5))
x = np.arange(1, 11)
d1 = allN.groupby('TEAD1_dec').dAct.agg(['median', lambda v: v.quantile(.25), lambda v: v.quantile(.75)])
ax[0].plot(x, d1.iloc[:, 0], 'o-', c='#C0392B', lw=2.5, ms=8, label='sub-threshold TEAD1 ChIP signal')
ax[0].fill_between(x, d1.iloc[:, 1], d1.iloc[:, 2], color='#C0392B', alpha=.12)
c1 = ctc.groupby('CTCF_dec').dAct.median()
ax[0].plot(x, c1.values, 's--', c='#555555', lw=2, ms=7, label='control: CTCF ChIP signal')
ax[0].axhline(0, c='k', lw=.7)
ax[0].set_xticks(x); ax[0].set_xlabel('decile of ChIP signal in uninfected cells (low → high)')
ax[0].set_ylabel('activity change of element, log2FC\n(½ ATAC + ½ H3K27ac)')
ax[0].set_title(f'{len(allN):,} active distal elements WITHOUT a TEAD1 peak', fontsize=12)
ax[0].legend(frameon=False, fontsize=11, loc='lower left')
cols = {'strong': '#C0392B', 'medium': '#E59866', 'weak': '#AAB7B8'}
bins = ['<5kb', '5-20kb', '20-100kb', '>100kb']
for k in ('strong', 'medium', 'weak'):
    ax[1].plot(range(4), [nb.loc[b, k] for b in bins], 'o-', c=cols[k], lw=2.5, ms=8, label=f'{k} TEAD1 loss there')
ax[1].axhline(0, c='k', lw=.7)
ax[1].set_xticks(range(4)); ax[1].set_xticklabels(bins)
ax[1].set_xlabel('distance to the nearest TEAD1-bound element')
ax[1].set_ylabel('median activity change, log2FC')
ax[1].set_title('Non-TEAD1 elements fall with nearby TEAD1 loss', fontsize=12)
ax[1].legend(frameon=False, fontsize=11)
fig.tight_layout(); fig.savefig(OUT / 'fig_step23_hidden_TEAD.png', dpi=200); plt.close(fig)
log('\nfigure written')
(OUT / 'report.txt').write_text('\n'.join(LOG) + '\n')
