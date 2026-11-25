#!/usr/bin/env python3
"""Step 13a v2 (no baseMean, 6 GroupKFold chromosome blocks as in step 11, chromosome bootstrap) - is the landscape effect an artefact of linearity?
Linear (OLS) vs gradient boosting (LightGBM) on the same feature sets, chromosome-held-out CV,
outcomes HS68 dRNA (shrunk) and NHDF unshrunk MLE LFC (HS68 features). Ablations (out-of-sample dR2 with
paired gene bootstrap), H1 contrast on out-of-fold predictions, HS68 -> NHDF transfer, SHAP.
Usage: python 41_gbm.py <inputs_dir> <out_dir> [n_threads]
"""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd
import lightgbm as lgb
sys.path.insert(0, str(Path(__file__).parent))
import common
common.GENE.remove('lbm')                      # v2: no DESeq2 baseMean (proxy of LFC shrinkage)
from common import load, landscape_features, collapse_side, folds6, chrom_boot, r2, ols_fit_predict, OUTCOMES

INP, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
NT = int(sys.argv[3]) if len(sys.argv) > 3 else 8
REP = open(OUT / 'report_gbm_v2.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); REP.write(s + '\n'); REP.flush()

G, E = load(INP)
F, grp = landscape_features(G, E)
Fc, grpc = collapse_side(F, grp)
D = pd.concat([G, F, Fc.drop(columns=['ln_n', 'l_cc_tot', 'l_act_tot'])], axis=1)
S0 = grp['GENE'] + grp['TEAD'] + grp['PROMCHG']
SETS = {
    'S0_no_landscape': S0,
    'S_comp_sizefree': S0 + grp['COMP'] + grp['CHG'],
    'S_size_only': S0 + grp['SIZE'],
    'S_full': S0 + grp['SIZE'] + grp['ACT'] + grp['NT'] + grp['COMP'] + grp['CHG'],
    'S_full_minus_counts': S0 + grp['ACT'] + grp['NT'] + grp['COMP'] + grp['CHG'],   # step-11 style: drop only counts + contact
    'S_full_noside': S0 + grpc['SIZE'] + grpc['ACT'] + grpc['NT'] + [c for c in grp['COMP'] if c != 'share_down'] + grp['CHG'],
    'S_full_noTEAD1': grp['GENE'] + grp['PROMCHG'] + grp['SIZE'] + grp['ACT'] + [c for c in grp['COMP'] if 'TEAD1' not in c] + grp['CHG'],
}
log(f'genes {len(D)}; features: ' + ', '.join(f'{k}={len(v)}' for k, v in SETS.items()))
fold = folds6(D); NF = 6
log('fold sizes', np.bincount(fold).tolist())
PAR = dict(n_estimators=600, learning_rate=0.03, num_leaves=15, min_child_samples=40, subsample=0.8, subsample_freq=1,
           colsample_bytree=0.8, reg_lambda=1.0, n_jobs=NT, verbose=-1)
SEEDS = [1, 2, 3]

def oof(y, cols, model):
    X = D[cols].to_numpy(float); p = np.full(len(D), np.nan)
    ok = np.isfinite(y)
    for f in range(NF):
        tr, te = ok & (fold != f), fold == f
        if model == 'ols':
            p[te] = ols_fit_predict(X[tr], y[tr], X[te])
        else:
            p[te] = np.mean([lgb.LGBMRegressor(random_state=s, **PAR).fit(X[tr], y[tr]).predict(X[te]) for s in SEEDS], axis=0)
    return p

t0 = time.time(); PRED, rows = {}, []
for yc in OUTCOMES:
    y = D[yc].to_numpy(float)
    for sn, cols in SETS.items():
        for m in ['ols', 'gbm']:
            p = oof(y, cols, m); PRED[(yc, sn, m)] = p
            rows.append(dict(outcome=yc, set=sn, model=m, n=int(np.isfinite(y).sum()), R2=r2(y, p)))
    log(f'{yc} done ({time.time()-t0:.0f}s)')
R2 = pd.DataFrame(rows); R2.to_csv(OUT / 'r2_oof_v2.tsv', sep='\t', index=False)
log('\n1. Out-of-fold R2 (chromosome-held-out, 5 folds)')
log(R2.pivot_table(index=['set'], columns=['outcome', 'model'], values='R2').round(3).to_string())

# paired gene bootstrap for key differences
rng = np.random.default_rng(13)
COMP = [('size vs no landscape', 'S_size_only', 'S0_no_landscape'),
        ('size-free landscape vs none', 'S_comp_sizefree', 'S0_no_landscape'),
        ('size beyond size-free landscape', 'S_full', 'S_comp_sizefree'),
        ('strand side (full vs side-collapsed)', 'S_full', 'S_full_noside'),
        ('all TEAD1 information', 'S_full', 'S_full_noTEAD1'),
        ('counts + contact only (step-11 test)', 'S_full', 'S_full_minus_counts')]
drows = []
for yc in OUTCOMES:
    y = D[yc].to_numpy(float); ok = np.isfinite(y); idx = np.flatnonzero(ok)
    for m in ['ols', 'gbm']:
        for lab, a, b in COMP:
            pa, pb = PRED[(yc, a, m)], PRED[(yc, b, m)]
            est = r2(y[ok], pa[ok]) - r2(y[ok], pb[ok])
            bs = []
            for _ in range(500):
                i = chrom_boot(D.chr.values, idx, rng); bs.append(r2(y[i], pa[i]) - r2(y[i], pb[i]))
            drows.append(dict(outcome=yc, model=m, comparison=lab, dR2=est, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
DR = pd.DataFrame(drows); DR.to_csv(OUT / 'delta_r2_v2.tsv', sep='\t', index=False)
log('\n2. Out-of-sample dR2 with 95% paired chromosome-bootstrap CI')
for r in DR.itertuples():
    log(f'  {r.outcome:14s} {r.model:4s} {r.comparison:38s} {r.dR2:+.4f} [{r.lo:+.4f}; {r.hi:+.4f}]')

# H1 contrast reproduced by out-of-fold predictions?
H = D[D.h1_set == 1]
def contrast(v):
    d = pd.DataFrame({'v': v, 'm': H.manyAlt, 'a': H.dT_dist, 'b': H.dT_prom, 'c': H.cls}).dropna()
    X = np.column_stack([np.ones(len(d)), d.m, d.a, d.b, d.c]); b = np.linalg.lstsq(X, d.v, rcond=None)[0]
    e = d.v - X @ b; XtXi = np.linalg.pinv(X.T @ X); hh = np.einsum('ij,jk,ik->i', X, XtXi, X)
    S = X * (e / (1 - hh)).to_numpy()[:, None]; se = np.sqrt(np.diag(XtXi @ (S.T @ S) @ XtXi))
    return b[1], b[1] - 1.96 * se[1], b[1] + 1.96 * se[1]
hrows = [dict(what='observed dRNA', model='-', set='-', **dict(zip(['beta', 'lo', 'hi'], contrast(H.dRNA.to_numpy()))))]
for sn in SETS:
    for m in ['ols', 'gbm']:
        hrows.append(dict(what='OOF prediction', model=m, set=sn, **dict(zip(['beta', 'lo', 'hi'], contrast(PRED[('dRNA', sn, m)][H.index])))))
HC = pd.DataFrame(hrows); HC.to_csv(OUT / 'h1_contrast_on_predictions_v2.tsv', sep='\t', index=False)
log('\n3. H1 contrast (small TEAD1 tercile, manyAlt vs TEAD1-only; + dT_dist, dT_prom, cls) on out-of-fold predictions')
log(HC.round(3).to_string(index=False))

# transfer HS68 -> NHDF: model trained on HS68 dRNA (other chromosomes) predicts NHDF outcome
trows = []
for sn in ['S0_no_landscape', 'S_full']:
    for m in ['ols', 'gbm']:
        p = PRED[('dRNA', sn, m)]
        for yc in OUTCOMES[1:]:
            y = D[yc].to_numpy(float); ok = np.isfinite(y) & np.isfinite(p)
            rho = pd.Series(y[ok]).rank().corr(pd.Series(p[ok]).rank())
            trows.append(dict(set=sn, model=m, target=yc, spearman=rho))
TR = pd.DataFrame(trows); TR.to_csv(OUT / 'transfer_hs68_to_nhdf_v2.tsv', sep='\t', index=False)
log('\n4. Transfer: HS68-trained out-of-fold predictions vs NHDF outcomes (Spearman)')
log(TR.pivot_table(index=['set', 'model'], columns='target', values='spearman').round(3).to_string())

# SHAP on the full GBM trained on all HS68 genes
import shap
cols = SETS['S_full']; y = D.dRNA.to_numpy(float); X = D[cols]
mdl = lgb.LGBMRegressor(random_state=1, **PAR).fit(X, y)
sv = shap.TreeExplainer(mdl).shap_values(X)
SV = pd.DataFrame(sv, columns=cols, index=D.index)
gmap = {c: g for g in ['GENE', 'TEAD', 'PROMCHG', 'SIZE', 'ACT', 'NT', 'COMP', 'CHG'] for c in grp[g]}
GS = SV.T.groupby(pd.Series(gmap)).sum().T
GS.assign(gene_id=D.gene_id.values).to_csv(OUT / 'shap_group_sums_per_gene_v2.tsv.gz', sep='\t', index=False)
imp = pd.DataFrame({'mean_abs_group_shap': GS.abs().mean(), 'sd': GS.std()}).sort_values('mean_abs_group_shap', ascending=False)
log('\n5. SHAP (full GBM, HS68): mean |group SHAP| per gene')
log(imp.round(4).to_string())
nb = pd.cut(D.n_all, [0, 1, 2, 3, 5, 8, 12, 20, 100], labels=['1', '2', '3', '4-5', '6-8', '9-12', '13-20', '21+'])
curve = pd.DataFrame({'n_bin': nb, 'SIZE': GS.SIZE, 'ACT': GS.ACT, 'NT': GS.NT, 'COMP': GS.COMP, 'TEAD': GS.TEAD,
                      'dRNA': D.dRNA}).groupby('n_bin', observed=True).agg(['median', 'size'])
curve.to_csv(OUT / 'shap_by_n_elements_v2.tsv', sep='\t')
log('\n6. Median SHAP of landscape-size features (and others) by number of distal elements')
log(curve.xs('median', axis=1, level=1).round(3).assign(n=curve[('SIZE', 'size')]).to_string())
up = [c for c in cols if '_up_' in c]; dn = [c for c in cols if '_down_' in c]
log(f'\n7. Side: mean |SHAP| of upstream bins {SV[up].abs().sum(1).mean():.4f} vs downstream bins {SV[dn].abs().sum(1).mean():.4f}')
hs = GS.loc[H.index].groupby(H.manyAlt).mean()
log('\n8. Mean group SHAP in the H1 subset (0 = TEAD1-only, 1 = manyAlt)'); log(hs.round(3).to_string())
log(f'\ndone in {time.time()-t0:.0f}s')
