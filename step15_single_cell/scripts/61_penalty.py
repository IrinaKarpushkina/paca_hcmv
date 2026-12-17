#!/usr/bin/env python3
"""Step 15b - landscape-size penalty as a function of the viral load of single cells (pre-registered in PREDICTIONS.md).
Deviation from the plan, decided after QC and before any host response was computed: the dataset has no mock condition
(every cell carries ambient viral RNA, viral fraction >= 0.003). Reference = cells of the condition with the lowest
viral load (barcode GFP_pBA571-62, both lanes) at ambient level; bystanders = cells of all other conditions at the same
ambient level; infected = cells above the ambient level, split into 5 quantile bins of viral fraction.
Usage: python 61_penalty.py <results_dir_with_load_qc> <predefined_gene_sets.tsv> <out_dir>"""
import sys, math, numpy as np, pandas as pd, scipy.sparse as sp
from pathlib import Path
RS, GS, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]); OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / 'report_penalty.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); REP.write(s + '\n'); REP.flush()
def p2(z): return 2 * (1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2))))

C = pd.read_csv(RS / 'cells_qc.tsv.gz', sep='\t'); Gn = pd.read_csv(RS / 'genes.tsv.gz', sep='\t')
M = sp.load_npz(RS / 'matrix_genes_x_cells.npz').tocsc()
# ---- QC (MAD-based, fixed before computing responses)
lh = np.log10(C.host_UMI); med, mad = lh.median(), (lh - lh.median()).abs().median()
keep = (C.number_of_cells == 1) & (C.guide_identity != '*') & C.guide_identity.notna() \
       & (lh > med - 3 * 1.4826 * mad) & (C.n_host_genes >= 1000) & (C.mito_frac < C.mito_frac.median() + 3 * 1.4826 * (C.mito_frac - C.mito_frac.median()).abs().median())
C = C[keep].copy(); log(f'cells after QC: {len(C)} of {len(keep)}')
# ---- load classes
REFBC = 'GFP_pBA571-62'
amb = {g: C[(C.guide_identity == REFBC) & (C.gemgroup == g)].viral_frac.quantile(0.95) for g in [1, 2]}
C['ambient'] = C.viral_frac <= C.gemgroup.map(amb)
C['cls'] = np.where(C.ambient & (C.guide_identity == REFBC), 'reference',
            np.where(C.ambient, 'bystander', 'infected'))
inf = C.cls == 'infected'
C.loc[inf, 'cls'] = 'load_' + (pd.qcut(C.loc[inf, 'viral_frac'], 5, labels=False) + 1).astype(str)
log('ambient threshold (95th percentile of viral fraction in the reference condition): ' + ', '.join(f'lane {g}: {v:.4f}' for g, v in amb.items()))
log(C.groupby('cls').agg(n=('viral_frac', 'size'), vf_median=('viral_frac', 'median'), host_UMI=('host_UMI', 'median')).round(4).to_string())
# ---- pseudobulk over host genes, CPM on host UMIs
host = ~Gn.viral.to_numpy()
Gn['key'] = Gn.id.str.replace(r'\.\d+$', '', regex=True)
S = pd.read_csv(GS, sep='\t'); S['key'] = S.gene_id.str.replace(r'\.\d+$', '', regex=True)
idx = {c: np.flatnonzero((C.cls == c).to_numpy()) for c in C.cls.unique()}
col = C.index.to_numpy()
def pb(cells):
    v = np.asarray(M[:, cells].sum(1)).ravel(); v = np.where(host, v, 0); return v / v.sum() * 1e6
CPM = pd.DataFrame({c: pb(C.index.to_numpy()[i]) for c, i in idx.items()}); CPM['key'] = Gn.key
CPM = CPM.groupby('key').sum()
D = S.merge(CPM, left_on='key', right_index=True)
D = D[D.reference >= 10].copy()                               # expressed in the reference (>= 10 CPM)
log(f'genes with HS68 landscape features and >= 10 CPM in the reference: {len(D)}')
GROUPS = ['bystander'] + [f'load_{k}' for k in range(1, 6)]
for g in GROUPS: D[f'r_{g}'] = np.log2((D[g] + 1) / (D.reference + 1))
D['logCPM_ref'] = np.log2(D.reference + 1)
COV = ['abc_TEAD1_share_HiChIP', 'dT_dist', 'dT_prom', 'logTPM', 'prom_CpG_oe', 'log_len', 'prom_ATAC', 'prom_K27', 'cls']
def ols(y, cols, d):
    d = d[[y] + cols].replace([np.inf, -np.inf], np.nan).dropna(); Y = d[y].to_numpy(float)
    X = np.column_stack([np.ones(len(d)), d[cols].to_numpy(float)]); XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ X.T @ Y
    e = Y - X @ b; h = np.einsum('ij,jk,ik->i', X, XtXi, X); Sx = X * (e / (1 - h))[:, None]
    se = np.sqrt(np.diag(XtXi @ (Sx.T @ Sx) @ XtXi)); return pd.DataFrame({'b': b, 'se': se}, index=['const'] + cols), len(d)
rows = []
for g in GROUPS:
    for spec, cols in [('model2', ['ln_all'] + COV), ('model2+HFFexpr', ['ln_all'] + COV + ['logCPM_ref'])]:
        t, n = ols(f'r_{g}', cols, D); b, se = t.loc['ln_all']; bs, ses = t.loc['abc_TEAD1_share_HiChIP']
        q = D.groupby('size_quartile')[f'r_{g}'].median()
        rows.append(dict(group=g, spec=spec, n=n, beta_size=b, lo=b - 1.96 * se, hi=b + 1.96 * se, p=p2(b / se),
                         beta_TEAD1share=bs, lo_s=bs - 1.96 * ses, hi_s=bs + 1.96 * ses, median_response=D[f'r_{g}'].median(),
                         Q4_minus_Q1=q['Q4'] - q['Q1'], vf_median=C[C.cls == g].viral_frac.median(), cells=len(idx[g])))
T = pd.DataFrame(rows); T.to_csv(OUT / 'penalty_by_load.tsv', sep='\t', index=False)
log('\nP1/P2/P4/P5. Size penalty by viral-load group (response = log2 pseudobulk CPM vs reference)')
for r in T.itertuples():
    log(f'  {r.group:10s} {r.spec:15s} cells {r.cells:5d} vf {r.vf_median:.3f} | beta ln(1+n) {r.beta_size:+.3f} [{r.lo:+.3f}; {r.hi:+.3f}] p={r.p:.1e}'
        f' | TEAD1 share {r.beta_TEAD1share:+.3f} [{r.lo_s:+.3f}; {r.hi_s:+.3f}] | Q4-Q1 {r.Q4_minus_Q1:+.3f} | median resp {r.median_response:+.3f}')
m2 = T[(T.spec == 'model2') & T.group.str.startswith('load')]
rho = pd.Series(m2.beta_size.values).corr(pd.Series(range(len(m2))), method='spearman')
log(f'\nP1 trend: Spearman(beta_size, load bin) = {rho:+.2f} over 5 bins')
top = 'load_5'
dec = pd.qcut(D.l_cc_tot.rank(method='first'), 10, labels=False) + 1
log('P3. Top-load bin: median response by decile of total distal contact: ' + ', '.join(f'{k}: {v:+.3f}' for k, v in D.groupby(dec)[f'r_{top}'].median().items()))
H = D[D.h1_group.isin(['manyAlt', 'TEAD1_only'])].assign(manyAlt=lambda x: (x.h1_group == 'manyAlt').astype(float))
log('P6. H1 contrast (manyAlt - TEAD1-only; + dT_dist, dT_prom, cls) by group:')
for g in GROUPS:
    t, n = ols(f'r_{g}', ['manyAlt', 'dT_dist', 'dT_prom', 'cls'], H); b, se = t.loc['manyAlt']
    log(f'  {g:10s} {b:+.3f} [{b - 1.96 * se:+.3f}; {b + 1.96 * se:+.3f}] (n = {n}: {int(H.manyAlt.sum())} manyAlt)')
# sensitivity: each lane separately (lane 1 ~ MOI 0.5?, lane 2 ~ MOI 5?)
log('\nSensitivity: per lane (pseudobulk within lane, same reference definition)')
for lane in [1, 2]:
    sub = C[C.gemgroup == lane]
    ref = pb(sub.index[sub.cls == 'reference'].to_numpy())
    out = []
    for g in GROUPS:
        cells = sub.index[sub.cls == g].to_numpy()
        if len(cells) < 50: out.append(f'{g}: n<50'); continue
        cp = pd.DataFrame({'g': pb(cells), 'ref': ref, 'key': Gn.key}).groupby('key').sum()
        dd = S.merge(cp, left_on='key', right_index=True); dd = dd[dd.ref >= 10].copy(); dd['r'] = np.log2((dd.g + 1) / (dd.ref + 1))
        t, n = ols('r', ['ln_all'] + COV, dd); b, se = t.loc['ln_all']; out.append(f'{g} ({len(cells)} cells): {b:+.3f} [{b - 1.96 * se:+.3f}; {b + 1.96 * se:+.3f}]')
    log(f'  lane {lane}: ' + ' | '.join(out))
D.to_csv(OUT / 'gene_responses_by_load.tsv.gz', sep='\t', index=False)
C.to_csv(OUT / 'cells_classified.tsv.gz', sep='\t', index=False)
log('done')
