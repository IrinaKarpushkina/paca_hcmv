#!/usr/bin/env python3
"""Step 13c - functional-ANOVA-style decomposition of the gradient-boosting model with SHAP interaction values.
Compact, interpretable feature set (no baseMean). Questions:
  (1) how much of the model's signal is main effects vs pairwise interactions;
  (2) is there an interaction TEAD1 loss x non-TEAD1 landscape (beta7 of model 1, +0.043) and with which sign;
  (3) size x activity: does a strong landscape soften the size penalty (step 11 finding)?
OOF R2 of the compact model (6 chromosome blocks) is reported to show the model is competitive.
Usage: python 44_interactions.py <inputs_dir> <out_dir> [n_threads]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, lightgbm as lgb, shap
sys.path.insert(0, str(Path(__file__).parent))
import common
if 'lbm' in common.GENE: common.GENE.remove('lbm')
from common import load, landscape_features, folds6, r2

INP, OUT = Path(sys.argv[1]), Path(sys.argv[2]); NT = int(sys.argv[3]) if len(sys.argv) > 3 else 8
REP = open(OUT / 'report_interactions.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); REP.write(s + '\n'); REP.flush()
G, E = load(INP); F, grp = landscape_features(G, E)
D = pd.concat([G, F], axis=1)
D['ln_N'] = np.log1p(D.n_N); D['ln_T'] = np.log1p(D.n_T)
FEAT = common.GENE + ['dT_dist', 'dT_prom', 'prom_T', 'dprom_ATAC', 'dprom_K27', 'dprom_TEAD1',
                      'ln_N', 'ln_T', 'l_cc_tot', 'mean_act', 'max_act', 'cc_share_TEAD1', 'mean_logdist', 'mean_dAct', 'mean_dC', 'mean_GC']
y = D.dRNA.to_numpy(float); X = D[FEAT]
PAR = dict(n_estimators=500, learning_rate=0.03, num_leaves=15, min_child_samples=40, subsample=0.8, subsample_freq=1,
           colsample_bytree=0.8, reg_lambda=1.0, n_jobs=NT, verbose=-1)
fold = folds6(D); p = np.full(len(D), np.nan)
for f in range(6):
    tr, te = fold != f, fold == f
    p[te] = np.mean([lgb.LGBMRegressor(random_state=s, **PAR).fit(X[tr], y[tr]).predict(X[te]) for s in [1, 2, 3]], 0)
log(f'compact GBM ({len(FEAT)} features): out-of-fold R2 = {r2(y, p):.3f} (6 chromosome blocks)')

mdl = lgb.LGBMRegressor(random_state=1, **PAR).fit(X, y)
I = shap.TreeExplainer(mdl).shap_interaction_values(X)            # n x p x p; diagonal = main effects
I = np.asarray(I); n, k, _ = I.shape
main = np.abs(np.einsum('nii->ni', I)).mean(0)
offd = np.abs(I).mean(0); np.fill_diagonal(offd, 0)
log(f'\n1. Decomposition of mean |SHAP|: main effects {main.sum():.4f}, pairwise interactions {offd.sum():.4f} '
    f'(interactions = {offd.sum() / (main.sum() + offd.sum()):.1%})')
M = pd.Series(main, index=FEAT).sort_values(ascending=False)
log('   main effects (mean |SHAP|):'); log(M.round(4).to_string())
pairs = [(FEAT[a], FEAT[b], 2 * offd[a, b]) for a in range(k) for b in range(a + 1, k)]
P = pd.DataFrame(pairs, columns=['f1', 'f2', 'mean_abs_interaction']).sort_values('mean_abs_interaction', ascending=False)
P.to_csv(OUT / 'shap_interaction_pairs.tsv', sep='\t', index=False)
log('\n2. Strongest pairwise interactions (mean |SHAP interaction|, both halves)'); log(P.head(15).round(4).to_string(index=False))
for a, b in [('dT_dist', 'ln_N'), ('dT_dist', 'l_cc_tot'), ('l_cc_tot', 'mean_act'), ('l_cc_tot', 'max_act'), ('ln_N', 'cc_share_TEAD1')]:
    r = P[((P.f1 == a) & (P.f2 == b)) | ((P.f1 == b) & (P.f2 == a))].iloc[0]
    log(f'   {a} x {b}: {r.mean_abs_interaction:.4f} (rank {int(P.index.get_loc(r.name)) + 1} of {len(P)})')

def slope_by_tertile(fx, fz, label):
    ix, iz = FEAT.index(fx), FEAT.index(fz)
    inter = 2 * I[:, ix, iz]; xv = D[fx].to_numpy(float); zv = D[fz].to_numpy(float)
    q = pd.qcut(pd.Series(zv).rank(method='first'), 3, labels=['low', 'mid', 'high'])
    out = []
    for t in ['low', 'mid', 'high']:
        m = (q == t).to_numpy() & np.isfinite(xv)
        b = np.polyfit(xv[m], inter[m], 1)[0]; out.append(f'{t} {fz}: {b:+.4f}')
    log(f'   {label}: slope of interaction SHAP on {fx} by tertile of {fz}: ' + '; '.join(out))
log('\n3. Direction of key interactions')
slope_by_tertile('dT_dist', 'ln_N', 'H1 (beta7 > 0 means steeper TEAD1-loss dependence with more non-TEAD1 input)')
slope_by_tertile('l_cc_tot', 'mean_act', 'size x activity (positive = strong landscapes soften the size penalty)')
# H1 in model form: dependence of prediction on TEAD1 loss, by non-TEAD1 landscape tertile (main + interaction)
ix = FEAT.index('dT_dist'); tot = I[:, ix, :].sum(1)                 # total SHAP of dT_dist
q = pd.qcut(D.ln_N.rank(method='first'), 3, labels=['low', 'mid', 'high'])
rows = []
for t in ['low', 'mid', 'high']:
    m = (q == t).to_numpy() & (D.prom_T.to_numpy() >= 0)
    b = np.polyfit(D.dT_dist.to_numpy(float)[m], tot[m], 1)[0]; rows.append(f'{t}: {b:+.3f}')
log('   total SHAP of dT_dist vs dT_dist, slope by non-TEAD1 tertile (model-1 analogue: 0.145 -> 0.28): ' + '; '.join(rows))
log('\ndone')
