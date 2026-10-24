#!/usr/bin/env python3
"""Step 10 - alternative explanations of the landscape effect (midterm feedback, 21.10.2026).

Does the H1 / Model 2 result survive alternatives that the earlier steps did not test?
  1  expression level and LFC shrinkage (HS68 betaPrior LFC; NHDF apeglm vs MLE)
  2  permutation null (landscape size shuffled within expression x class strata)
  3  size vs composition: collinearity of log(1+n) and the TEAD1 share
  4  clustering: super-enhancer-like stitched clusters (ROSE-style, 12.5 kb) vs dispersed elements
  5  sharing: private vs shared elements (elements linked to several genes)
  6  count vs total contact vs distance (head-to-head, R2)
Pure numpy statistics (OLS with HC3 SE), as in step 7. Run from the repo root:
  python3 vadim_step10_alternatives/scripts/31_alternatives.py
"""
import math
from pathlib import Path
import numpy as np, pandas as pd

R = Path('.').resolve()
OUT = R / 'vadim_step10_alternatives' / 'results'; OUT.mkdir(parents=True, exist_ok=True)
REP = OUT / 'report.txt'; open(REP, 'w').close()
rng = np.random.default_rng(10)
ROWS = []

def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    with open(REP, 'a') as fh: fh.write(s + '\n')

def p2(z): return 2 * (1 - 0.5 * (1 + math.erf(abs(float(z)) / math.sqrt(2))))

def ols(df, y, xs):
    d = df[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    Y = d[y].to_numpy(float); X = np.column_stack([np.ones(len(d)), d[xs].to_numpy(float)])
    XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ X.T @ Y; e = Y - X @ b
    h = np.einsum('ij,jk,ik->i', X, XtXi, X)
    S = X * (e / np.clip(1 - h, 1e-9, None))[:, None]
    se = np.sqrt(np.diag(XtXi @ (S.T @ S) @ XtXi))
    r2 = 1 - (e @ e) / ((Y - Y.mean()) @ (Y - Y.mean()))
    t = pd.DataFrame(dict(beta=b, se=se, lo=b - 1.96 * se, hi=b + 1.96 * se,
                          p=[p2(z) for z in b / se]), index=['const'] + xs)
    return t, len(d), r2

def show(df, y, xs, label, keep, section, tag=None):
    t, n, r2 = ols(df, y, xs)
    log(f'  {label} (n={n}, R2={r2:.3f})')
    for k in keep:
        r = t.loc[k]
        log(f'      {k:24s} {r.beta:+.3f} [{r.lo:+.3f}; {r.hi:+.3f}]  p={r.p:.1e}')
        ROWS.append(dict(section=section, model=tag or label, term=k, beta=r.beta, lo=r.lo, hi=r.hi, p=r.p, n=n, R2=r2))
    return t

BASE = ['logTPM', 'prom_CpG_oe', 'log_len', 'prom_ATAC', 'prom_K27', 'cls']
MAIN = ['ln_all', 'abc_TEAD1_share_HiChIP', 'dT_dist', 'dT_prom'] + BASE
H1B = ['manyAlt', 'dT_dist', 'dT_prom', 'cls']

G = pd.read_csv(R / 'vadim_step7_h1_mechanism' / 'results' / 'genes_final.tsv.gz', sep='\t')
for c in ['dT_dist', 'dT_prom', 'cls']: G[c] = G[c].fillna(0)
G['lbm'] = np.log10(G.baseMean + 1)
D = G[np.isfinite(G.dRNA) & (G.n_all >= 1)].copy()
S = G[(G['T'] == 'small') & G.alt.isin(['high', 'none'])].copy()
S['manyAlt'] = (S.alt == 'high').astype(float)
log(f'Genes with >=1 distal HiChIP link: {len(D)}; H1 contrast (small TEAD1 tercile, manyAlt vs TEAD1-only): '
    f'{int(S.manyAlt.sum())} vs {int((1 - S.manyAlt).sum())}\n')

log('0. Reference models')
show(D, 'dRNA', MAIN, 'Model 2 (step 7, 1c)', ['ln_all', 'abc_TEAD1_share_HiChIP'], '0_ref', 'Model 2')
show(S, 'dRNA', H1B, 'H1 contrast (step 6, M2)', ['manyAlt'], '0_ref', 'H1 contrast')
log('')

# ------------------------------------------------------------------ 1 expression / shrinkage
log('1. Expression level and LFC shrinkage')
log(f'  Spearman(baseMean, n elements) = {pd.Series(D.baseMean).rank().corr(pd.Series(D.n_all).rank()):+.3f}; '
    f'Spearman(baseMean, dRNA) = {D.baseMean.rank().corr(D.dRNA.rank()):+.3f}')
show(D, 'dRNA', MAIN + ['lbm'], 'a. Model 2 + log10 baseMean', ['ln_all', 'lbm'], '1_expr', 'Model 2 + baseMean')
show(S, 'dRNA', H1B + ['lbm'], 'b. H1 contrast + log10 baseMean', ['manyAlt', 'lbm'], '1_expr', 'H1 + baseMean')
show(S, 'dRNA', H1B + ['lbm', 'logTPM'], 'c. H1 contrast + baseMean + TPM', ['manyAlt'], '1_expr', 'H1 + baseMean + TPM')
log('  d. Model 2 within baseMean quartiles (shrinkage is negligible in the top quartiles):')
D['bmq'] = pd.qcut(D.baseMean, 4, labels=['Q1', 'Q2', 'Q3', 'Q4'])
for q, dq in D.groupby('bmq', observed=True):
    show(dq, 'dRNA', MAIN, f'     {q} (baseMean {dq.baseMean.min():.0f}-{dq.baseMean.max():.0f})', ['ln_all'], '1_expr', f'Model 2, baseMean {q}')
log('  e. NHDF: apeglm-shrunk vs unshrunk MLE log2FC, same HS68 features (+ log10 baseMean):')
N = R / 'vadim_step3_nhdf_external' / 'results' / 'step21_nhdf_de'
for f in ['total_72h', 'TT_72h', 'total_96h', 'TT_96h']:
    d = pd.read_csv(N / f'deseq2_{f}.tsv.gz', sep='\t')[['key', 'log2FC']].rename(columns={'log2FC': f'mle_{f}'})
    G2 = G.merge(d, on='key', how='left'); D2 = G2[G2.n_all >= 1].copy(); D2['lbmN'] = np.log10(D2[f'bm_{f}'] + 1)
    S2 = G2[(G2['T'] == 'small') & G2.alt.isin(['high', 'none'])].copy(); S2['manyAlt'] = (S2.alt == 'high').astype(float)
    S2['lbmN'] = np.log10(S2[f'bm_{f}'] + 1)
    for kind, y in [('shrunk', f'y_{f}'), ('MLE', f'mle_{f}')]:
        show(D2, y, MAIN + ['lbmN'], f'     Model 2, NHDF {f} {kind}', ['ln_all'], '1_nhdf', f'NHDF {f} {kind}: Model 2')
        show(S2, y, H1B + ['lbmN'], f'     H1, NHDF {f} {kind}', ['manyAlt'], '1_nhdf', f'NHDF {f} {kind}: H1')
log('')

# ------------------------------------------------------------------ 2 permutation null
log('2. Permutation null (landscape size shuffled within baseMean-decile x gene-class strata)')
def perm(df, y, xs, term, strata, B=2000):
    d = df[[y] + xs + [strata]].replace([np.inf, -np.inf], np.nan).dropna().reset_index(drop=True)
    Y = d[y].to_numpy(float); X = np.column_stack([np.ones(len(d)), d[xs].to_numpy(float)])
    j = 1 + xs.index(term); obs = (np.linalg.lstsq(X, Y, rcond=None)[0])[j]
    groups = [np.flatnonzero(d[strata].to_numpy() == s) for s in d[strata].unique()]
    v0 = X[:, j].copy(); out = np.empty(B)
    for b in range(B):
        v = v0.copy()
        for g in groups: v[g] = v0[rng.permutation(g)]
        X[:, j] = v; out[b] = np.linalg.lstsq(X, Y, rcond=None)[0][j]
    X[:, j] = v0
    pe = (1 + (np.abs(out) >= abs(obs)).sum()) / (B + 1)
    return obs, out, pe
D['stratum'] = pd.qcut(D.baseMean, 10, labels=False).astype(str) + '_' + D.cls.astype(str)
S['stratum'] = pd.qcut(S.baseMean, 5, labels=False).astype(str) + '_' + S.cls.astype(str)
for lab, df, xs, term in [('Model 2: ln_all', D, MAIN, 'ln_all'), ('H1 contrast: manyAlt', S, H1B, 'manyAlt')]:
    obs, out, pe = perm(df, 'dRNA', xs, term, 'stratum')
    log(f'  {lab:22s} observed {obs:+.3f}; null mean {out.mean():+.3f}, SD {out.std():.3f}, '
        f'95% [{np.percentile(out, 2.5):+.3f}; {np.percentile(out, 97.5):+.3f}]; permutation p = {pe:.1e} (B=2000)')
    ROWS.append(dict(section='2_perm', model=lab, term=term, beta=obs, lo=np.percentile(out, 2.5), hi=np.percentile(out, 97.5), p=pe, n=len(df), R2=np.nan))
log('')

# ------------------------------------------------------------------ 3 collinearity
log('3. Size vs composition: collinearity')
Z = D[['ln_all', 'abc_TEAD1_share_HiChIP']].dropna()
r = Z.corr().iloc[0, 1]
def vif(df, xs, c):
    t, n, r2 = ols(df, c, [x for x in xs if x != c]); return 1 / (1 - r2)
log(f'  r(ln_all, TEAD1 share) = {r:+.3f}; VIF ln_all = {vif(D, MAIN, "ln_all"):.2f}, VIF TEAD1 share = {vif(D, MAIN, "abc_TEAD1_share_HiChIP"):.2f}')
D['ln_T'] = np.log1p(D.n_T)
show(D, 'dRNA', ['ln_N', 'ln_T', 'dT_dist', 'dT_prom'] + BASE, 'a. TEAD1 and non-TEAD1 element counts as separate terms', ['ln_N', 'ln_T'], '3_comp', 'counts split by TEAD1')
log('')

# ------------------------------------------------------------------ 4 & 5 clustering and sharing
L = pd.read_csv(R / 'vadim_step1_distal_landscape' / 'results' / 'element_gene_links.tsv.gz', sep='\t')
L = L[L.link == 'HiChIP'].copy()
E = L.drop_duplicates('element_id')[['element_id', 'chr', 'start', 'end', 'activity']].sort_values(['chr', 'start']).reset_index(drop=True)
cid = np.empty(len(E), int); k = -1; prev_chr, prev_end = None, -1e18
for i, (c, s, e) in enumerate(zip(E.chr, E.start, E.end)):
    if c != prev_chr or s - prev_end > 12500: k += 1; prev_end = e
    else: prev_end = max(prev_end, e)
    prev_chr = c; cid[i] = k
E['cluster'] = cid
C = E.groupby('cluster').agg(sig=('activity', 'sum'), n_el=('activity', 'size')).sort_values('sig').reset_index()
x = np.arange(len(C)) / (len(C) - 1); yv = C.sig.to_numpy() / C.sig.max()
# ROSE: cutoff where a line of slope (max/n) is tangent to the ranked signal curve -> maximise x - y
cut_i = int(np.argmin(yv - x)); cut = C.sig.iloc[cut_i]
C['SE'] = C.sig > cut
E = E.merge(C[['cluster', 'SE']], on='cluster')
log(f'4. Stitched clusters (12.5 kb, ROSE-style) of {len(E)} HiChIP-linked elements: {len(C)} clusters, '
    f'{int(C.SE.sum())} super-enhancer-like ({C.loc[C.SE, "n_el"].sum()} elements, signal cutoff {cut:.2f})')
L = L.merge(E[['element_id', 'cluster', 'SE']], on='element_id')
share = L.groupby('element_id').gene_id.nunique().rename('n_genes')
L = L.merge(share, on='element_id')
A = L.groupby('gene_id').agg(n_clusters=('cluster', 'nunique'), hasSE=('SE', 'max'), n_SE_el=('SE', 'sum'),
                              mean_lshare=('n_genes', lambda v: np.log(v).mean()),
                              n_private=('n_genes', lambda v: (v == 1).sum()), n_shared=('n_genes', lambda v: (v > 1).sum())).reset_index()
D = D.merge(A, on='gene_id', how='left')
for c in ['n_clusters', 'n_SE_el', 'n_private', 'n_shared']: D[c] = D[c].fillna(0)
D['hasSE'] = D.hasSE.fillna(False).astype(float)
D['ln_clusters'] = np.log1p(D.n_clusters); D['el_per_cluster'] = D.n_all / D.n_clusters.replace(0, np.nan)
D['ln_private'] = np.log1p(D.n_private); D['ln_shared'] = np.log1p(D.n_shared)
log(f'  genes with an SE-like cluster: {int(D.hasSE.sum())} / {len(D)}; median elements {D.loc[D.hasSE==1,"n_all"].median():.0f} vs {D.loc[D.hasSE==0,"n_all"].median():.0f}')
log(f'  median dRNA: SE genes {D.loc[D.hasSE==1,"dRNA"].median():+.3f}, others {D.loc[D.hasSE==0,"dRNA"].median():+.3f}')
show(D, 'dRNA', MAIN + ['hasSE'], 'a. Model 2 + has SE-like cluster', ['ln_all', 'hasSE'], '4_cluster', 'Model 2 + hasSE')
show(D, 'dRNA', ['ln_clusters', 'el_per_cluster'] + MAIN[1:], 'b. number of independent clusters vs elements per cluster', ['ln_clusters', 'el_per_cluster'], '4_cluster', 'clusters vs density')
show(D, 'dRNA', ['ln_all', 'ln_clusters'] + MAIN[1:], 'c. elements and clusters together', ['ln_all', 'ln_clusters'], '4_cluster', 'elements + clusters')
Big = D[D.n_all >= 4]
show(Big, 'dRNA', MAIN + ['hasSE'], 'd. genes with >= 4 elements only: SE vs dispersed', ['ln_all', 'hasSE'], '4_cluster', '>=4 elements: hasSE')
log('')
log('5. Sharing: elements linked to one gene (private) vs to several genes (shared)')
log(f'  elements linked to >1 gene: {(share > 1).mean():.2f}; median genes per element {share.median():.0f}')
show(D, 'dRNA', MAIN + ['mean_lshare'], 'a. Model 2 + mean log(genes per element)', ['ln_all', 'mean_lshare'], '5_share', 'Model 2 + sharing')
show(D, 'dRNA', ['ln_private', 'ln_shared'] + MAIN[1:], 'b. private and shared counts as separate terms', ['ln_private', 'ln_shared'], '5_share', 'private vs shared')
log('')

# ------------------------------------------------------------------ 6 count vs contact vs distance
log('6. Count vs total contact vs distance (same genes)')
for lab, xs in [('count only', ['ln_all']), ('total contact only', ['l_sum_cc']), ('mean distance only', ['l_mean_dist']),
                ('count + contact + distance', ['ln_all', 'l_sum_cc', 'l_mean_dist'])]:
    show(D, 'dRNA', xs + MAIN[1:], f'  {lab}', xs, '6_contact', lab)
log(f'  Spearman(n elements, total contact) = {D.n_all.rank().corr(D.l_sum_cc.rank()):+.3f}')

pd.DataFrame(ROWS).to_csv(OUT / 'alternatives_summary.tsv', sep='\t', index=False)
log('\nwritten: report.txt, alternatives_summary.tsv')
