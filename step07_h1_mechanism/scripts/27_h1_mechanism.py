#!/usr/bin/env python3
"""Step 7 - mechanism of the H1 effect.

Question: why do genes with a LARGE distal landscape (and a small TEAD1 share) lose more RNA
than genes driven mainly by TEAD1, at equal TEAD1 loss? Step 6 showed the penalty is not about
TEAD1 at all (it is the same in genes without any TEAD1), and is not explained by the promoter,
gene architecture or loop-call loss.

Stages: core | dose | neigh | nhdf
Pure numpy statistics (no scipy/statsmodels on this machine): OLS with HC3 standard errors,
gene bootstrap, normal-approximation p-values, rank statistics.
Run from the repo root:  python3 step07_h1_mechanism/scripts/27_h1_mechanism.py core
"""
import os, sys, math
from pathlib import Path
import numpy as np, pandas as pd

R = Path('.').resolve()
DATA = Path(os.environ.get('HCMV_DATA', R / '_data_local'))
OUT = R / 'step07_h1_mechanism' / 'results'; OUT.mkdir(parents=True, exist_ok=True)
stage = sys.argv[1] if len(sys.argv) > 1 else 'core'
rng = np.random.default_rng(7)

def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    with open(OUT / f'report_{stage}.txt', 'a') as fh: fh.write(s + '\n')

def ncdf(z): return 0.5 * (1 + math.erf(z / math.sqrt(2)))
def p2(z): return 2 * (1 - ncdf(abs(float(z))))

def ols(df, y, xs, const=True):
    d = df[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    Y = d[y].to_numpy(float); X = d[xs].to_numpy(float)
    if const: X = np.column_stack([np.ones(len(d)), X])
    names = (['const'] if const else []) + xs
    XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ X.T @ Y
    e = Y - X @ b
    h = np.einsum('ij,jk,ik->i', X, XtXi, X)
    S = (X * (e / np.clip(1 - h, 1e-9, None))[:, None])
    V = XtXi @ (S.T @ S) @ XtXi
    se = np.sqrt(np.diag(V))
    return pd.DataFrame(dict(term=names, beta=b, se=se, z=b / se,
                             p=[p2(t) for t in b / se], lo=b - 1.96 * se, hi=b + 1.96 * se)).set_index('term'), len(d), e, d.index

def show(df, y, xs, label, keep=None):
    t, n, _, _ = ols(df, y, xs)
    keep = keep or xs
    log(f'  {label} (n={n})')
    for k in keep:
        r = t.loc[k]
        log(f'      {k:22s} {r.beta:+.3f} [{r.lo:+.3f}; {r.hi:+.3f}]  p={r.p:.1e}')
    return t, n

def boot_beta(df, y, xs, term, B=2000):
    d = df[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    Y = d[y].to_numpy(float); X = np.column_stack([np.ones(len(d)), d[xs].to_numpy(float)])
    j = ([ 'const'] + xs).index(term); out = np.empty(B)
    for b in range(B):
        i = rng.integers(0, len(d), len(d))
        out[b] = (np.linalg.pinv(X[i].T @ X[i]) @ X[i].T @ Y[i])[j]
    return np.percentile(out, [2.5, 97.5])

def spearman(a, b):
    m = np.isfinite(a) & np.isfinite(b); a, b = a[m], b[m]
    ra = pd.Series(a).rank().to_numpy(); rb = pd.Series(b).rank().to_numpy()
    r = np.corrcoef(ra, rb)[0, 1]; n = len(a)
    return r, p2(r * math.sqrt(max(n - 2, 1) / max(1 - r * r, 1e-12))), n

def mw(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    r = pd.Series(np.concatenate([a, b])).rank().to_numpy()
    n1, n2 = len(a), len(b); U = r[:n1].sum() - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2; sd = math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    return float(np.median(a) - np.median(b)), p2((U - mu) / sd), n1, n2

def genes():
    G = pd.read_csv(R / 'step06_h1_explain' / 'results' / 'gene_features_and_loops.tsv.gz', sep='\t')
    G['n_N'] = G.n_nonTEAD1_HiChIP; G['n_T'] = G.n_TEAD1_HiChIP
    G['n_all'] = G.n_distal_HiChIP
    G['ln_N'] = np.log1p(G.n_N); G['ln_all'] = np.log1p(G.n_all)
    G['mean_act_N'] = G.act_nonTEAD1_HiChIP / G.n_N.replace(0, np.nan)
    G['l_mean_act_N'] = np.log1p(G.mean_act_N)
    G['manyAlt'] = (G.group_H2 == 'smallTEAD1_manyAlt').astype(float)
    G['adRNA'] = G.dRNA.abs()
    G['hasT'] = (G.n_T > 0).astype(float)
    for c in ['dT_dist', 'dT_prom', 'cls']: G[c] = G[c].fillna(0)
    return G

BASE = ['logTPM', 'prom_CpG_oe', 'log_len', 'prom_ATAC', 'prom_K27', 'cls']
TEADC = ['dT_dist', 'dT_prom', 'lA_T']

if stage == 'core':
    open(OUT / 'report_core.txt', 'w').close()
    G = genes()
    D = G[np.isfinite(G.dRNA) & (G.n_all >= 1)].copy()
    log(f'Genes with >=1 distal HiChIP link and measured dRNA: {len(D)}; without any TEAD1 element: {(D.n_T==0).sum()}')
    log(f'median dRNA {D.dRNA.median():+.3f}; share down {(D.dRNA<0).mean():.2f}\n')

    log('1. What is the predictor? (outcome dRNA, HC3 CI)')
    show(D, 'dRNA', ['lA_N', 'lA_T'] + TEADC[:2] + BASE, 'a. activity of non-TEAD1 vs TEAD1 landscape', ['lA_N', 'lA_T'])
    show(D, 'dRNA', ['ln_N', 'l_mean_act_N', 'lA_T'] + TEADC[:2] + BASE, 'b. number of elements vs mean activity per element', ['ln_N', 'l_mean_act_N'])
    show(D, 'dRNA', ['ln_all', 'abc_TEAD1_share_HiChIP'] + TEADC[:2] + BASE, 'c. total landscape size vs TEAD1 share of input', ['ln_all', 'abc_TEAD1_share_HiChIP'])
    N0 = D[D.n_T == 0]
    show(N0, 'dRNA', ['ln_N', 'l_mean_act_N'] + BASE, 'd. genes WITHOUT any TEAD1 element', ['ln_N', 'l_mean_act_N'])
    lo, hi = boot_beta(D, 'dRNA', ['ln_N', 'l_mean_act_N', 'lA_T'] + TEADC[:2] + BASE, 'ln_N')
    log(f'      bootstrap CI for ln_N (all linked genes): [{lo:+.3f}; {hi:+.3f}]\n')

    log('2. Is it direction or amplitude? (does a big landscape dampen induction too?)')
    up = D[D.dRNA > 0.2]; dn = D[D.dRNA < -0.2]
    show(D, 'adRNA', ['ln_N', 'lA_T'] + TEADC[:2] + BASE, 'a. |dRNA| ~ landscape size', ['ln_N'])
    show(up, 'dRNA', ['ln_N', 'lA_T'] + TEADC[:2] + BASE, f'b. induced genes only (n={len(up)})', ['ln_N'])
    show(dn, 'dRNA', ['ln_N', 'lA_T'] + TEADC[:2] + BASE, f'c. repressed genes only (n={len(dn)})', ['ln_N'])
    log('')

    log('3. Dose-response: median dRNA by number of distal elements (all linked genes)')
    b = pd.cut(D.n_all, [0, 1, 2, 3, 5, 8, 100], labels=['1', '2', '3', '4-5', '6-8', '9+'])
    t = D.groupby(b, observed=True).agg(n=('dRNA', 'size'), med=('dRNA', 'median'), med_up=('dRNA', lambda x: (x > 0).mean()))
    log(t.round(3).to_string()); log('')
    b2 = pd.cut(N0.n_all, [0, 1, 2, 3, 5, 100], labels=['1', '2', '3', '4-5', '6+'])
    log('   same, genes without TEAD1 elements:')
    log(N0.groupby(b2, observed=True).agg(n=('dRNA', 'size'), med=('dRNA', 'median')).round(3).to_string()); log('')

    log('4. Does the penalty depend on the promoter? (interaction terms)')
    D['lN_x_CpG'] = D.ln_N * (D.prom_CpG_oe - D.prom_CpG_oe.mean())
    D['lN_x_K27'] = D.ln_N * (D.prom_K27 - D.prom_K27.mean())
    D['lN_x_TPM'] = D.ln_N * (D.logTPM - D.logTPM.mean())
    D['lN_x_hasT'] = D.ln_N * D.hasT
    show(D, 'dRNA', ['ln_N', 'lN_x_CpG', 'lN_x_K27', 'lN_x_TPM', 'lN_x_hasT', 'lA_T'] + TEADC[:2] + BASE,
         'a. all interactions together', ['ln_N', 'lN_x_CpG', 'lN_x_K27', 'lN_x_TPM', 'lN_x_hasT'])
    log('')

    log('5. Matched comparison (manyAlt vs TEAD1_only, nearest neighbour on logTPM/CpG/log_len/dT_dist)')
    S = D[D.group_H2.isin(['smallTEAD1_manyAlt', 'TEAD1_only'])].dropna(subset=['logTPM', 'prom_CpG_oe', 'log_len'])
    A = S[S.manyAlt == 1]; B = S[S.manyAlt == 0]
    cols = ['logTPM', 'prom_CpG_oe', 'log_len', 'dT_dist']
    mu, sd = S[cols].mean(), S[cols].std()
    za = ((A[cols] - mu) / sd).to_numpy(); zb = ((B[cols] - mu) / sd).to_numpy()
    used = set(); pairs = []
    for i in range(len(za)):
        d = np.sqrt(((zb - za[i]) ** 2).sum(1))
        for j in np.argsort(d):
            if j not in used and d[j] < 0.5:
                used.add(j); pairs.append((A.dRNA.iloc[i], B.dRNA.iloc[j])); break
    pr = np.array(pairs)
    diff = pr[:, 0] - pr[:, 1]
    bootm = np.array([np.median(diff[rng.integers(0, len(diff), len(diff))]) for _ in range(2000)])
    log(f'   matched pairs: {len(pr)}; median dRNA manyAlt {np.median(pr[:,0]):+.3f} vs matched TEAD1_only {np.median(pr[:,1]):+.3f}')
    log(f'   median paired difference {np.median(diff):+.3f} [{np.percentile(bootm,2.5):+.3f}; {np.percentile(bootm,97.5):+.3f}]\n')

    log('6. Group characteristics that the model may be standing in for (medians, Mann-Whitney)')
    rows = []
    for c in ['n_all', 'n_N', 'act_nonTEAD1_HiChIP', 'mean_act_N', 'logTPM', 'prom_CpG_oe', 'log_len',
              'abc_TEAD1_share_HiChIP', 'dT_dist', 'dA_N', 'frac_retained', 'n_links']:
        if c not in S: continue
        d, p, n1, n2 = mw(S.loc[S.manyAlt == 1, c].to_numpy(float), S.loc[S.manyAlt == 0, c].to_numpy(float))
        rows.append(dict(feature=c, med_manyAlt=S.loc[S.manyAlt == 1, c].median(), med_ref=S.loc[S.manyAlt == 0, c].median(), p=p))
    log(pd.DataFrame(rows).round(4).to_string(index=False))
    D.to_csv(OUT / 'genes_core.tsv.gz', sep='\t', index=False)

if stage == 'dose':
    open(OUT / 'report_dose.txt', 'w').close()
    G = genes(); D = G[np.isfinite(G.dRNA) & (G.n_all >= 1)].copy()
    L = pd.read_csv(R / 'step01_distal_landscape' / 'results' / 'element_gene_links.tsv.gz', sep='\t')
    L = L[L.link == 'HiChIP']
    C = pd.read_csv(R / 'step02_buffering_model' / 'results' / 'element_changes.tsv.gz', sep='\t')
    M = pd.read_csv(DATA / 'cache' / 'element_motifs.tsv.gz', sep='\t')
    L = L.merge(C[['element_id', 'dATAC', 'dK27', 'dAct']], on='element_id', how='left') \
         .merge(M[['element_id', 'GC_full', 'CpG_oe', 'TWIST', 'TCF4', 'AP1', 'CEBP']], on='element_id', how='left')
    L['w'] = L.abc_fraction.fillna(0)
    L['w_dAct'] = L.w * L.dAct
    agg = L.groupby('gene_id').agg(
        n_link=('element_id', 'size'), sum_act=('activity', 'sum'), mean_act=('activity', 'mean'),
        max_act=('activity', 'max'), mean_dAct=('dAct', 'mean'), med_dAct=('dAct', 'median'),
        sum_w_dAct=('w_dAct', 'sum'), mean_dK27=('dK27', 'mean'), mean_dATAC=('dATAC', 'mean'),
        mean_GC=('GC_full', 'mean'), mean_CpG=('CpG_oe', 'mean'), mean_dist=('distance', 'mean'),
        mean_cc=('cc', 'mean'), sum_cc=('cc', 'sum'), share_AP1=('AP1', 'mean'), share_Ebox=('TCF4', 'mean')).reset_index()
    agg['l_max_act'] = np.log1p(agg.max_act); agg['l_mean_act'] = np.log1p(agg.mean_act)
    agg['l_mean_dist'] = np.log10(agg.mean_dist.clip(lower=1e3)); agg['l_sum_cc'] = np.log1p(agg.sum_cc)
    D = D.merge(agg, on='gene_id', how='left')
    D['hasT'] = (D.n_T > 0).astype(float)
    D['lN_x_hasT'] = D.ln_all * D.hasT
    D['lN_x_mdAct'] = D.ln_all * (D.mean_dAct - D.mean_dAct.mean())
    D['lN_x_GC'] = D.ln_all * (D.mean_GC - D.mean_GC.mean())

    log('1. Functional form: linear in the number of elements, or in log(n)?')
    for v, lab in [('n_all', 'n'), ('ln_all', 'log(1+n)')]:
        t, n, e, idx = ols(D, 'dRNA', [v] + TEADC[:2] + BASE)
        ss = 1 - (e ** 2).sum() / ((D.loc[idx, 'dRNA'] - D.loc[idx, 'dRNA'].mean()) ** 2).sum()
        log(f'   {lab:9s} beta={t.loc[v].beta:+.4f} [{t.loc[v].lo:+.4f}; {t.loc[v].hi:+.4f}]  R2={ss:.4f} (n={n})')
    log('')

    log('2. Is the penalty explained by what happens to the gene\'s own elements?')
    show(D, 'dRNA', ['ln_all', 'mean_dAct'] + TEADC[:2] + BASE, 'a. + mean activity change of its elements', ['ln_all', 'mean_dAct'])
    show(D, 'dRNA', ['ln_all', 'sum_w_dAct'] + TEADC[:2] + BASE, 'b. + ABC-weighted total activity change (dose model)', ['ln_all', 'sum_w_dAct'])
    show(D, 'dRNA', ['ln_all', 'mean_dAct', 'mean_GC', 'share_Ebox', 'share_AP1'] + TEADC[:2] + BASE,
         'c. + sequence composition and motif make-up of its elements', ['ln_all', 'mean_dAct', 'mean_GC', 'share_Ebox', 'share_AP1'])
    show(D, 'dRNA', ['ln_all', 'lN_x_mdAct', 'lN_x_GC', 'mean_dAct', 'mean_GC'] + TEADC[:2] + BASE,
         'd. does the per-element loss scale the penalty?', ['ln_all', 'lN_x_mdAct', 'lN_x_GC'])
    log('')

    log('3. Many weak vs few strong elements (at equal total input)')
    show(D, 'dRNA', ['ln_all', 'l_mean_act', 'l_max_act'] + TEADC[:2] + BASE, 'a. number, mean and strongest element', ['ln_all', 'l_mean_act', 'l_max_act'])
    D['share_max'] = D.max_act / D.sum_act.replace(0, np.nan)
    show(D, 'dRNA', ['ln_all', 'share_max'] + TEADC[:2] + BASE, 'b. concentration of input in the single best element', ['ln_all', 'share_max'])
    log('')

    log('4. Contacts and distance')
    show(D, 'dRNA', ['ln_all', 'l_sum_cc', 'l_mean_dist'] + TEADC[:2] + BASE, 'a. + HiChIP contact sum and distance', ['ln_all', 'l_sum_cc', 'l_mean_dist'])
    show(D.dropna(subset=['frac_retained']), 'dRNA', ['ln_all', 'frac_retained', 'log_cc_ratio'] + TEADC[:2] + BASE,
         'b. + loop retention in HCMV', ['ln_all', 'frac_retained', 'log_cc_ratio'])
    log('')

    log('5. TEAD1 vs non-TEAD1 elements once the number is in the model')
    show(D, 'dRNA', ['ln_all', 'abc_TEAD1_share_HiChIP', 'dT_dist', 'dT_prom'] + BASE,
         'a. share of input from TEAD1 elements', ['ln_all', 'abc_TEAD1_share_HiChIP', 'dT_dist'])
    show(D, 'dRNA', ['ln_all', 'lN_x_hasT', 'hasT'] + TEADC[:2] + BASE, 'b. does having TEAD1 change the per-element penalty?', ['ln_all', 'lN_x_hasT', 'hasT'])
    D.to_csv(OUT / 'genes_with_element_aggregates.tsv.gz', sep='\t', index=False)

if stage == 'neigh':
    open(OUT / 'report_neigh.txt', 'w').close()
    D = pd.read_csv(OUT / 'genes_with_element_aggregates.tsv.gz', sep='\t')
    D = D[np.isfinite(D.dRNA)].sort_values(['chr', 'gene_tss']).reset_index(drop=True)
    for W, tag in [(200_000, '200kb'), (1_000_000, '1Mb')]:
        nb, cnt = np.full(len(D), np.nan), np.zeros(len(D))
        for c, idx in D.groupby('chr').groups.items():
            idx = np.array(idx); pos = D.gene_tss.values[idx]; y = D.dRNA.values[idx]
            o = np.argsort(pos); idx, pos, y = idx[o], pos[o], y[o]
            cs = np.concatenate([[0], np.cumsum(y)])
            lo = np.searchsorted(pos, pos - W, 'left'); hi = np.searchsorted(pos, pos + W, 'right')
            s = cs[hi] - cs[lo] - y; k = hi - lo - 1
            nb[idx] = np.where(k > 0, s / np.maximum(k, 1), np.nan); cnt[idx] = k
        D[f'nb_{tag}'] = nb; D[f'nbn_{tag}'] = cnt
    log('1. Is the drop organised at the level of genomic neighbourhoods?')
    for tag in ['200kb', '1Mb']:
        r, p, n = spearman(D.dRNA.to_numpy(), D[f'nb_{tag}'].to_numpy())
        r2, _, _ = spearman(D.ln_all.to_numpy(), D[f'nb_{tag}'].to_numpy())
        log(f'   +-{tag}: rho(dRNA, mean dRNA of neighbours) = {r:+.3f} (p={p:.1e}, n={n}); rho(landscape size, neighbours\' dRNA) = {r2:+.3f}')
    log('')
    log('2. Does the landscape penalty survive adjustment for the neighbourhood?')
    show(D, 'dRNA', ['ln_all', 'nb_1Mb', 'nbn_1Mb'] + TEADC[:2] + BASE, 'a. + mean dRNA of genes within 1 Mb', ['ln_all', 'nb_1Mb', 'nbn_1Mb'])
    show(D, 'dRNA', ['ln_all', 'nb_200kb', 'nbn_200kb'] + TEADC[:2] + BASE, 'b. + mean dRNA of genes within 200 kb', ['ln_all', 'nb_200kb'])
    show(D, 'dRNA', ['ln_all', 'l_sum_cc', 'nb_1Mb'] + TEADC[:2] + BASE, 'c. contacts and neighbourhood together', ['ln_all', 'l_sum_cc', 'nb_1Mb'])
    log('')
    log('3. Residual autocorrelation (full model residuals vs neighbours\' residuals, 1 Mb)')
    t, n, e, idx = ols(D, 'dRNA', ['ln_all', 'l_sum_cc'] + TEADC[:2] + BASE)
    Dr = D.loc[idx].copy(); Dr['res'] = e
    nb = np.full(len(Dr), np.nan)
    for c, g in Dr.groupby('chr'):
        pos = g.gene_tss.to_numpy(); y = g.res.to_numpy(); o = np.argsort(pos); pos, y = pos[o], y[o]
        cs = np.concatenate([[0], np.cumsum(y)])
        lo = np.searchsorted(pos, pos - 1_000_000, 'left'); hi = np.searchsorted(pos, pos + 1_000_000, 'right')
        s = cs[hi] - cs[lo] - y; k = hi - lo - 1
        nb[Dr.index.get_indexer(g.index[o])] = np.where(k > 0, s / np.maximum(k, 1), np.nan)
    r, p, nn = spearman(Dr.res.to_numpy(), nb)
    log(f'   rho(residual, neighbours\' residual) = {r:+.3f} (p={p:.1e}, n={nn})')
    D.to_csv(OUT / 'genes_with_neighbourhood.tsv.gz', sep='\t', index=False)

if stage == 'nhdf':
    open(OUT / 'report_nhdf.txt', 'w').close()
    D = pd.read_csv(OUT / 'genes_with_neighbourhood.tsv.gz', sep='\t')
    D['key'] = D.gene_id.str.split('.').str[0]
    N = R / 'step03_nhdf_external' / 'results' / 'step21_nhdf_de'
    outs = {}
    for f in ['total_72h', 'total_96h', 'TT_72h', 'TT_96h']:
        d = pd.read_csv(N / f'deseq2_{f}.tsv.gz', sep='\t')[['key', 'lfc_shrunk', 'baseMean']].dropna()
        outs[f] = d.rename(columns={'lfc_shrunk': f'y_{f}', 'baseMean': f'bm_{f}'})
    for f, d in outs.items(): D = D.merge(d, on='key', how='left')
    for t in ['72h', '96h']:
        lim = pd.read_csv(N / f'limma_fraction_x_infection_{t}.tsv.gz', sep='\t')[['key', 'D_TT_minus_total']]
        D = D.merge(lim.rename(columns={'D_TT_minus_total': f'y_D_{t}'}), on='key', how='left')
    log('Effect of the HS68 landscape size on the NHDF response (HS68 features, NHDF outcome)')
    log('model: y ~ log(1+n distal elements) + TEAD1 loss + promoter/architecture covariates (HS68)')
    for f in ['total_72h', 'total_96h', 'TT_72h', 'TT_96h', 'D_72h', 'D_96h']:
        y = f'y_{f}'
        if y not in D: continue
        t, n = show(D, y, ['ln_all'] + TEADC[:2] + BASE, f'{f}', ['ln_all'])
        d2 = D.dropna(subset=[y]).copy()
        d2['ry'] = (d2[y].rank() / (len(d2) + 1))
        t2, _ = show(d2, 'ry', ['ln_all'] + TEADC[:2] + BASE, f'{f} (rank-normalised outcome, robustness to composition)', ['ln_all'])
    log('')
    log('HS68 reference for the same model:')
    show(D, 'dRNA', ['ln_all'] + TEADC[:2] + BASE, 'HS68 48 h', ['ln_all'])
    log('')
    log('Contact-sum version (l_sum_cc) in NHDF:')
    for f in ['total_96h', 'TT_96h']:
        show(D, f'y_{f}', ['ln_all', 'l_sum_cc'] + TEADC[:2] + BASE, f, ['ln_all', 'l_sum_cc'])
    D.to_csv(OUT / 'genes_with_nhdf.tsv.gz', sep='\t', index=False)

if stage == 'why':
    open(OUT / 'report_why.txt', 'w').close()
    D = pd.read_csv(OUT / 'genes_with_nhdf.tsv.gz', sep='\t')
    D = D[np.isfinite(D.dRNA)].copy()
    PROM = ['prom_ATAC', 'prom_K27', 'prom_CpG_oe', 'prom_GC', 'log_len']
    log('1. Head-to-head: which summary of the landscape predicts the drop best? (same genes, R2)')
    rows = []
    for v, lab in [('ln_all', 'log(1+n elements)'), ('n_all', 'n elements'), ('lA_all', 'log(1+total activity)'),
                   ('l_sum_cc', 'log(1+total HiChIP contacts)'), ('l_mean_dist', 'log mean distance'),
                   ('abc_TEAD1_share_HiChIP', 'TEAD1 share of input')]:
        t, n, e, idx = ols(D, 'dRNA', [v] + TEADC[:2] + BASE)
        y = D.loc[idx, 'dRNA']; r2 = 1 - (e ** 2).sum() / ((y - y.mean()) ** 2).sum()
        rows.append(dict(predictor=lab, beta=t.loc[v].beta, lo=t.loc[v].lo, hi=t.loc[v].hi, R2=r2, n=n))
    t0, n0, e0, i0 = ols(D, 'dRNA', TEADC[:2] + BASE)
    y = D.loc[i0, 'dRNA']; rows.append(dict(predictor='(covariates only)', beta=np.nan, lo=np.nan, hi=np.nan,
                                            R2=1 - (e0 ** 2).sum() / ((y - y.mean()) ** 2).sum(), n=n0))
    log(pd.DataFrame(rows).round(4).to_string(index=False)); log('')

    log('2. Enhancer-driven share of the gene\'s output')
    t, n, e, idx = ols(D, 'logTPM', PROM)
    D['E_excess'] = np.nan; D.loc[idx, 'E_excess'] = e          # expression above what the promoter alone predicts
    r, p, nn = spearman(D.E_excess.to_numpy(), D.l_sum_cc.to_numpy())
    log(f'   rho(expression above promoter prediction, total contacts) = {r:+.3f} (p={p:.1e}, n={nn})')
    show(D, 'dRNA', ['E_excess'] + TEADC[:2] + BASE, 'a. drop ~ enhancer-driven excess expression', ['E_excess'])
    show(D, 'dRNA', ['E_excess', 'l_sum_cc'] + TEADC[:2] + BASE, 'b. both together', ['E_excess', 'l_sum_cc'])
    show(D, 'dRNA', ['E_excess', 'ln_all'] + TEADC[:2] + BASE, 'c. excess vs element count', ['E_excess', 'ln_all'])
    log('')

    log('3. Is it the mesenchymal / identity programme in disguise? (effect of l_sum_cc within strata)')
    rows = []
    def strat(d, lab):
        if len(d) < 150: return
        t, n, _, _ = ols(d, 'dRNA', ['l_sum_cc'] + TEADC[:2] + BASE)
        rows.append(dict(stratum=lab, n=n, beta=t.loc['l_sum_cc'].beta, lo=t.loc['l_sum_cc'].lo, hi=t.loc['l_sum_cc'].hi, p=t.loc['l_sum_cc'].p))
    strat(D[D.cls == 0], 'outside the EMT/adhesion/NF-kB class')
    strat(D[D.cls == 1], 'inside the EMT/adhesion/NF-kB class')
    strat(D[D.n_T == 0], 'genes without any TEAD1 element')
    for q, g in D.assign(q=pd.qcut(D.prom_CpG_oe, 4, labels=['CpG Q1 (low)', 'Q2', 'Q3', 'CpG Q4 (high)'])).groupby('q', observed=True): strat(g, str(q))
    for q, g in D.assign(q=pd.qcut(D.logTPM, 4, labels=['expr Q1 (low)', 'Q2', 'Q3', 'expr Q4 (high)'])).groupby('q', observed=True): strat(g, str(q))
    log(pd.DataFrame(rows).round(4).to_string(index=False)); log('')

    log('4. Size of the effect: median dRNA by decile of total distal contact')
    D['dec'] = pd.qcut(D.l_sum_cc, 10, labels=False, duplicates='drop')
    t = D.groupby('dec').agg(n=('dRNA', 'size'), med_contacts=('sum_cc', 'median'), med_n_elem=('n_all', 'median'),
                             med_dRNA=('dRNA', 'median'), share_down=('dRNA', lambda x: (x < 0).mean()))
    log(t.round(3).to_string()); log('')
    a = D.loc[D.dec == 9, 'dRNA'].to_numpy(); b = D.loc[D.dec == 0, 'dRNA'].to_numpy()
    d, p, n1, n2 = mw(a, b); log(f'   top vs bottom decile: median difference {d:+.3f} log2 (p={p:.1e}, n={n1}/{n2})\n')

    log('5. Asymmetry check on the virus-induced genes (do many-contact genes get induced less?)')
    up = D[D.dRNA > 0.5]; dn = D[D.dRNA < -0.5]
    for d_, lab in [(up, f'induced > +0.5 (n={len(up)})'), (dn, f'repressed < -0.5 (n={len(dn)})')]:
        show(d_, 'dRNA', ['l_sum_cc'] + TEADC[:2] + BASE, lab, ['l_sum_cc'])
    show(D, 'adRNA', ['l_sum_cc'] + TEADC[:2] + BASE, 'absolute change', ['l_sum_cc'])
    D.to_csv(OUT / 'genes_final.tsv.gz', sep='\t', index=False)

if stage == 'final':
    open(OUT / 'report_final.txt', 'w').close()
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    D = pd.read_csv(OUT / 'genes_final.tsv.gz', sep='\t')
    log('1. Physical contact or mere proximity? (elements counted by HiChIP loop vs by a +-100 kb window)')
    D['ln_win'] = np.log1p(D.n_distal_win)
    show(D, 'dRNA', ['ln_win'] + TEADC[:2] + BASE, 'a. window-linked element count alone', ['ln_win'])
    show(D, 'dRNA', ['ln_all', 'ln_win'] + TEADC[:2] + BASE, 'b. both', ['ln_all', 'ln_win'])
    log('')
    log('2. Summary coefficients for the figure')
    rows = []
    for y, lab in [('dRNA', 'HS68 48 h'), ('y_total_72h', 'NHDF total 72 h'), ('y_total_96h', 'NHDF total 96 h'),
                   ('y_TT_72h', 'NHDF TT 72 h'), ('y_TT_96h', 'NHDF TT 96 h')]:
        t, n, _, _ = ols(D, y, ['ln_all'] + TEADC[:2] + BASE)
        r = t.loc['ln_all']; rows.append(dict(outcome=lab, beta=r.beta, lo=r.lo, hi=r.hi, n=n))
    S = pd.DataFrame(rows); S.to_csv(OUT / 'landscape_penalty_by_dataset.tsv', sep='\t', index=False)
    log(S.round(3).to_string(index=False))
    dec = D.groupby('dec').agg(n=('dRNA', 'size'), med=('dRNA', 'median'), q1=('dRNA', lambda x: x.quantile(.25)),
                               q3=('dRNA', lambda x: x.quantile(.75)), elems=('n_all', 'median')).reset_index()
    dec.to_csv(OUT / 'dRNA_by_contact_decile.tsv', sep='\t', index=False)

    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.2))
    a = ax[0]
    a.fill_between(dec.dec, dec.q1, dec.q3, color='#9ecae1', alpha=.5)
    a.plot(dec.dec, dec.med, 'o-', color='#08519c')
    a.axhline(0, color='k', lw=.8)
    a.set_xticks(dec.dec); a.set_xticklabels([f'{int(e)}' for e in dec.elems], fontsize=8)
    a.set_xlabel('median number of distal elements (deciles of total HiChIP contact)')
    a.set_ylabel('$\\Delta$RNA, log2 (HCMV / mock)'); a.set_title('A  More distal input, bigger loss (HS68)')
    a = ax[1]
    lab = ['total landscape\nsize (log n)', 'total HiChIP\ncontact (log)', 'TEAD1 share\nof input', 'loop retention\nin HCMV']
    vals, los, his = [], [], []
    for v in ['ln_all', 'l_sum_cc', 'abc_TEAD1_share_HiChIP', 'frac_retained']:
        t, n, _, _ = ols(D, 'dRNA', [v] + TEADC[:2] + BASE); r = t.loc[v]
        vals.append(r.beta); los.append(r.beta - r.lo); his.append(r.hi - r.beta)
    a.barh(range(4), vals, xerr=[los, his], color=['#08519c', '#08519c', '#bdbdbd', '#bdbdbd'])
    a.set_yticks(range(4)); a.set_yticklabels(lab, fontsize=8); a.invert_yaxis()
    a.axvline(0, color='k', lw=.8); a.set_xlabel('effect on $\\Delta$RNA (log2 per unit)')
    a.set_title('B  Size of the landscape matters,\ncomposition does not')
    a = ax[2]
    yy = np.arange(len(S))
    a.errorbar(S.beta, yy, xerr=[S.beta - S.lo, S.hi - S.beta], fmt='o', color='#08519c')
    a.set_yticks(yy); a.set_yticklabels(S.outcome, fontsize=8); a.invert_yaxis()
    a.axvline(0, color='k', lw=.8); a.set_xlabel('effect of log(1+n elements) on $\\Delta$RNA')
    a.set_title('C  Reproduced in NHDF,\nincluding newly made RNA')
    for x in ax: x.spines[['top', 'right']].set_visible(False)
    fig.tight_layout(); fig.savefig(OUT / 'fig_step27_landscape_liability.png', dpi=200)
    log('\nfigure written: fig_step27_landscape_liability.png')
