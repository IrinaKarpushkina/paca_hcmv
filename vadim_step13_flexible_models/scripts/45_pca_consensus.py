#!/usr/bin/env python3
"""Step 13d - (a) PCA of landscape descriptors: are count, contact and activity one axis?
(b) consensus response: PC1 of the gene response across 5 datasets (HS68 48 h; NHDF total/TT-seq 72/96 h, unshrunk MLE),
and model 2 (OLS, HC3) on it and on each dataset in SD units. Numpy/pandas only. Run from the step folder."""
import sys, math
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, 'scripts')
from common import load, landscape_features
OUT = Path('results'); REP = open(OUT / 'report_pca_consensus.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); REP.write(s + '\n')
def p2(z): return 2 * (1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2))))
def ols(y, X, names):
    m = np.isfinite(y) & np.isfinite(X).all(1); y, X = y[m], X[m]; X = np.column_stack([np.ones(len(y)), X])
    XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ X.T @ y; e = y - X @ b; h = np.einsum('ij,jk,ik->i', X, XtXi, X)
    S = X * (e / (1 - h))[:, None]; se = np.sqrt(np.diag(XtXi @ (S.T @ S) @ XtXi))
    return pd.DataFrame({'beta': b, 'lo': b - 1.96 * se, 'hi': b + 1.96 * se, 'p': [p2(t) for t in b / se]}, index=['const'] + names), int(m.sum())

G, E = load('inputs'); F, grp = landscape_features(G, E); D = pd.concat([G, F], axis=1)
# (a) PCA of landscape descriptors
LC = ['ln_n', 'l_cc_tot', 'l_act_tot', 'n_up', 'n_down', 'mean_act', 'max_act', 'mean_logdist', 'share_TEAD1', 'cc_share_TEAD1',
      'share_AP1', 'share_TCF4', 'share_TWIST', 'mean_GC', 'mean_CpG', 'mean_shared', 'mean_dAct', 'mean_dK27', 'mean_dATAC', 'mean_dC']
Z = D[LC].astype(float); Z = Z.fillna(Z.median()); Z = (Z - Z.mean()) / Z.std()
U, s, Vt = np.linalg.svd(Z.to_numpy(), full_matrices=False); ev = s ** 2 / (s ** 2).sum()
L = pd.DataFrame(Vt[:4].T, index=LC, columns=['PC1', 'PC2', 'PC3', 'PC4'])
sc = pd.DataFrame(U[:, :4] * s[:4], columns=L.columns)
for c in L.columns:                                     # orient each PC so that ln_n loads positively (or mean_dAct for others)
    if L.loc['ln_n', c] < 0: L[c] *= -1; sc[c] *= -1
log('(a) PCA of 20 landscape descriptors (6,995 genes, standardized)')
log('   variance explained: ' + ', '.join(f'PC{i+1} {v:.1%}' for i, v in enumerate(ev[:6])))
log(L.round(2).to_string())
for c in L.columns:
    log(f'   {c}: Spearman with dRNA {sc[c].rank().corr(D.dRNA.rank()):+.3f}; with ln_n {sc[c].rank().corr(D.ln_n.rank()):+.3f}')
L.assign(variance=None).to_csv(OUT / 'pca_landscape_loadings.tsv', sep='\t')

# (b) consensus response
OC = ['dRNA', 'mle_total_72h', 'mle_total_96h', 'mle_TT_72h', 'mle_TT_96h']
R = D[OC].astype(float); ok = R.notna().all(1); Rz = (R[ok] - R[ok].mean()) / R[ok].std()
U2, s2, V2 = np.linalg.svd(Rz.to_numpy(), full_matrices=False); ev2 = s2 ** 2 / (s2 ** 2).sum()
pc1 = U2[:, 0] * s2[0]; load1 = V2[0]
if load1[0] < 0: pc1, load1 = -pc1, -load1
log(f'\n(b) Consensus response: {int(ok.sum())} genes with all 5 outcomes; PC1 explains {ev2[0]:.1%} (PC2 {ev2[1]:.1%})')
log('   PC1 loadings: ' + ', '.join(f'{o} {l:+.2f}' for o, l in zip(OC, load1)))
log('   correlation matrix of the 5 outcomes (Spearman):'); log(R[ok].rank().corr().round(2).to_string())
D.loc[ok, 'PC1_response'] = (pc1 - pc1.mean()) / pc1.std()
D['ln_all'] = np.log1p(D.n_all)
X2 = ['ln_all', 'abc_TEAD1_share_HiChIP', 'dT_dist', 'dT_prom', 'logTPM', 'prom_CpG_oe', 'log_len', 'prom_ATAC', 'prom_K27', 'cls']
rows = []
sub = D[ok]
for o in ['PC1_response'] + OC:
    y = sub[o].to_numpy(float); y = (y - np.nanmean(y)) / np.nanstd(y)
    t, n = ols(y, sub[X2].to_numpy(float), X2)
    r = t.loc['ln_all']; rs = t.loc['abc_TEAD1_share_HiChIP']
    rows.append(dict(outcome=o, n=n, beta_ln_all_SD=r.beta, lo=r.lo, hi=r.hi, p=r.p, beta_TEAD1share_SD=rs.beta, lo_s=rs.lo, hi_s=rs.hi))
T = pd.DataFrame(rows); T.to_csv(OUT / 'model2_on_consensus.tsv', sep='\t', index=False)
log('\n   Model 2 (same genes, outcome in SD units, HC3): log(1+n) and TEAD1 share')
for r in T.itertuples():
    log(f'   {r.outcome:14s} ln(1+n) {r.beta_ln_all_SD:+.3f} [{r.lo:+.3f}; {r.hi:+.3f}] p={r.p:.1e} | TEAD1 share {r.beta_TEAD1share_SD:+.3f} [{r.lo_s:+.3f}; {r.hi_s:+.3f}]')
dec = pd.qcut(sub.l_cc_tot, 10, labels=False) + 1
log('\n   Median consensus PC1 (SD) by decile of total distal contact: ' +
    ', '.join(f'{d}: {v:+.2f}' for d, v in sub.groupby(dec).PC1_response.median().items()))
D[['gene_id', 'PC1_response']].to_csv(OUT / 'consensus_response_pc1.tsv.gz', sep='\t', index=False)
