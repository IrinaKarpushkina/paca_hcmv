"""Step 2c (local, small tables): heterogeneity of the stratified 'many non-TEAD1 - only TEAD1' difference across
TEAD1-input terciles; covariate composition; per-tercile adjusted difference (OLS)."""
import pandas as pd, numpy as np
from pathlib import Path
O = Path(__file__).resolve().parents[1]/'step2_model'
d = pd.read_csv(O/'model_genes_HiChIP.tsv.gz', sep='\t'); d = d[d.dT_dist.notna()].copy()
nz = d.loc[d.has_N == 1, 'lA_N'].median()
d['alt'] = np.where(d.has_N == 0, 'none', np.where(d.lA_N <= nz, 'low', 'high'))
d['T'] = pd.qcut(d.lA_T, 3, labels=['small', 'medium', 'large'])
c = pd.read_csv(O/'stratified_cells.tsv', sep='\t'); rows = []
for (t, q), cc in c.groupby(['teadT', 'lossQ']):
    a = cc.set_index('alt'); rows.append((t, q, a.loc['high', 'mean'] - a.loc['none', 'mean'], a.loc['high', 'sem']**2 + a.loc['none', 'sem']**2))
r = pd.DataFrame(rows, columns=['t', 'q', 'dif', 'v']); w = 1/r.v; est = (w*r.dif).sum()/w.sum()
print('Cochran Q over 12 cells', round(float((w*(r.dif-est)**2).sum()), 1), 'df 11 (chi2 5% = 19.7)')
pt = []
for t, g in r.groupby('t'):
    ww = 1/g.v; e = (ww*g.dif).sum()/ww.sum(); s = ww.sum()**-0.5; pt.append((t, e, s)); print(t, 'pooled high-none', round(e, 3), '+-', round(1.96*s, 3))
pt = pd.DataFrame(pt, columns=['t', 'e', 's']); ww = 1/pt.s**2; ee = (ww*pt.e).sum()/ww.sum()
print('Q between terciles', round(float((ww*(pt.e-ee)**2).sum()), 2), 'df 2 (chi2 5% = 5.99)')
cols = ['dRNA', 'dT_dist', 'lA_T', 'lA_N', 'logTPM', 'dT_prom', 'prom_T', 'prom_ATAC', 'dA_N', 'n_distal_HiChIP']
print(d.groupby(['T', 'alt'], observed=True)[cols].median().round(2).to_string())
for t, g in d.groupby('T', observed=True):
    X = pd.get_dummies(g.alt)[['low', 'high']].astype(float)
    for v in ['dT_dist', 'lA_T', 'logTPM', 'dT_prom', 'prom_T', 'prom_ATAC']: X[v] = g[v]
    for extra in [False, True]:
        XX = X.copy()
        if extra: XX['dA_N'] = g.dA_N
        XX.insert(0, 'c', 1.0); y = g.dRNA.values; A = XX.values
        b, *_ = np.linalg.lstsq(A, y, rcond=None); res = y - A@b; s2 = res@res/(len(y)-A.shape[1]); se = np.sqrt(np.diag(s2*np.linalg.inv(A.T@A)))
        i = list(XX.columns).index('high'); print(t, 'adjusted high-none' + (' + dA_N' if extra else ''), round(b[i], 3), '+-', round(1.96*se[i], 3))
