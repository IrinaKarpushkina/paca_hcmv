#!/usr/bin/env python3
"""Step 26 — what explains the main H1 effect?

H1 result: at equal TEAD1 loss, genes with a SMALL TEAD1 share and a LARGE non-TEAD1 landscape
(group smallTEAD1_manyAlt, 259 genes) drop more than TEAD1-only genes of the same tercile (872 genes):
about -0.27 log2FC, robust to gene class, replicated in NHDF, already present in TT-seq at 72 h.
Their non-TEAD1 elements do NOT fall more (step 4), and the TWIST/E-box programme does not explain it (step 5).

Candidate explanations tested here (run from the repo root, stage by stage):
  A  large-hub vulnerability, not TEAD-specific: genes with large landscapes fall even without TEAD1
  B  promoter: the difference sits at the promoter (dATAC / dH3K27ac / dTEAD1 signal at TSS ±1 kb)
  C  gene architecture: gene length, promoter CpG, number of exons (host-shutoff sensitivity)
  D  3D contacts: the gene's HiChIP loops (UI) are lost in HCMV
Stages: features | loops | models
Local data: _data_local/bw (GSE254741 bigWigs, hg19.2bit, refGene), _data_local/elife/supp5.xlsx (eLife 101578).
"""
import sys, gzip
from pathlib import Path
import numpy as np
import pandas as pd

R = Path('.').resolve()
S6 = R / 'vadim_step6_h1_explain'; OUT = S6 / 'results'; OUT.mkdir(parents=True, exist_ok=True)
BW = R / '_data_local' / 'bw'; CACHE = R / '_data_local' / 'cache'; CACHE.mkdir(parents=True, exist_ok=True)
stage = sys.argv[1] if len(sys.argv) > 1 else 'features'

def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    with open(OUT / 'report.txt', 'a') as fh: fh.write(s + '\n')

def genes():
    G = pd.read_csv(R / 'vadim_step2_buffering_model' / 'results' / 'model_genes_HiChIP.tsv.gz', sep='\t')
    grp = pd.read_csv(R / 'vadim_step2_buffering_model' / 'results' / 'gene_groups_for_H2.tsv.gz', sep='\t')[['gene_id', 'T', 'alt', 'group_H2', 'cls']]
    return G.merge(grp, on='gene_id', how='left')

# ------------------------------------------------------------------ stage: features (B, C)
if stage == 'features':
    import pyBigWig, twobitreader
    open(OUT / 'report.txt', 'w').close()
    G = genes()
    # C: gene architecture from refGene (longest transcript per symbol)
    rows = []
    with gzip.open(BW / 'refGene.txt.gz', 'rt') as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if '_' in f[2]: continue
            rows.append((f[12], f[2], f[3], int(f[4]), int(f[5]), int(f[8])))
    rg = pd.DataFrame(rows, columns=['gene_name', 'chr_rg', 'strand_rg', 'txs', 'txe', 'n_exons'])
    rg['gene_len'] = rg.txe - rg.txs
    rg = rg.sort_values('gene_len', ascending=False).drop_duplicates('gene_name')
    G = G.merge(rg[['gene_name', 'gene_len', 'n_exons']], on='gene_name', how='left')
    tb = twobitreader.TwoBitFile(str(BW / 'hg19.2bit'))
    cpg, gcp = [], []
    for r in G.itertuples():
        s = tb[r.chr][max(0, r.gene_tss - 1000):r.gene_tss + 1000].upper(); n = len(s) - s.count('N')
        c, g = s.count('C'), s.count('G')
        cpg.append(s.count('CG') * n / max(c * g, 1)); gcp.append((c + g) / max(n, 1))
    G['prom_CpG_oe'] = cpg; G['prom_GC'] = gcp
    # B: promoter change from bigWigs (TSS ±1 kb), mean of replicates
    TR = {'ATAC': ('GSM8056975_ATAC_HS68_UI_rep1', 'GSM8056976_ATAC_HS68_UI_rep2', 'GSM8056977_ATAC_HS68_HCMV_rep1', 'GSM8056978_ATAC_HS68_HCMV_rep2'),
          'K27': ('GSM8056987_H3K27ac_ChIP_HS68_UI_rep1', 'GSM8056988_H3K27ac_ChIP_HS68_UI_rep2', 'GSM8056989_H3K27ac_ChIP_HS68_HCMV_rep1', 'GSM8056990_H3K27ac_ChIP_HS68_HCMV_rep2'),
          'TEAD1': ('GSM8056995_TEAD1_ChIP_HS68_UI_rep1', 'GSM8056996_TEAD1_ChIP_HS68_UI_rep2', 'GSM8056997_TEAD1_ChIP_HS68_HCMV_rep1', 'GSM8056998_TEAD1_ChIP_HS68_HCMV_rep2')}
    for a, fs in TR.items():
        hs = [pyBigWig.open(str(BW / f'{f}.hg19.bw')) for f in fs]
        v = np.zeros((len(G), 4))
        for i, r in enumerate(G.itertuples()):
            for j, h in enumerate(hs):
                try: v[i, j] = h.stats(r.chr, max(0, r.gene_tss - 1000), r.gene_tss + 1000, type='mean')[0] or 0
                except RuntimeError: v[i, j] = np.nan
        ui, hc = v[:, :2].mean(1), v[:, 2:].mean(1)
        G[f'prom_{a}_UI_bw'] = ui; G[f'dprom_{a}'] = np.log2((hc + 0.05) / (ui + 0.05))
    G.to_csv(CACHE / 'gene_features.tsv.gz', sep='\t', index=False)
    log('features: genes', len(G), '| gene_len NA', int(G.gene_len.isna().sum()))

# ------------------------------------------------------------------ stage: loops (D)
if stage == 'loops':
    x = pd.ExcelFile(R / '_data_local' / 'elife' / 'supp5.xlsx')
    hc = x.parse('HCMV loops - FDR < 0.01'); ui = x.parse('Uninfected loops - FDR < 0.01')
    B = 10000
    def key(df):
        a = (df.s1 // B).astype(int); b = (df.s2 // B).astype(int)
        return set(zip(df.chr1, np.minimum(a, b), np.maximum(a, b)))
    hset = key(hc)
    hcc = {(c, min(a, b), max(a, b)): v for c, a, b, v in zip(hc.chr1, (hc.s1 // B).astype(int), (hc.s2 // B).astype(int), hc.cc)}
    L = pd.read_csv(R / 'vadim_step1_distal_landscape' / 'results' / 'element_gene_links.tsv.gz', sep='\t')
    L = L[L.link == 'HiChIP'].copy()
    G = pd.read_csv(R / 'vadim_step1_distal_landscape' / 'results' / 'gene_landscape.tsv.gz', sep='\t')[['gene_id', 'gene_tss']]
    L = L.merge(G, on='gene_id')
    tb = (L.gene_tss // B).astype(int); eb = (((L.start + L.end) // 2) // B).astype(int)
    lo, hi = np.minimum(tb, eb), np.maximum(tb, eb)
    ret, cch = [], []
    for c, a, b in zip(L.chr, lo, hi):
        best = 0
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                k = (c, a + da, b + db)
                if k in hset: best = max(best, hcc.get(k, 0))
        ret.append(best > 0); cch.append(best)
    L['retained_HCMV'] = ret; L['cc_HCMV'] = cch
    L['w'] = L.abc_fraction.fillna(0)
    g = L.groupby('gene_id').apply(lambda d: pd.Series(dict(n_links=len(d), frac_retained=d.retained_HCMV.mean(),
                                                             w_retained=(d.w * d.retained_HCMV).sum() / max(d.w.sum(), 1e-9),
                                                             log_cc_ratio=np.log2((d.cc_HCMV.sum() + 1) / (d.cc.sum() + 1)))))
    g.to_csv(CACHE / 'gene_loops.tsv.gz', sep='\t')
    log(f'loops: UI links {len(L)}, retained in HCMV loop calls (±1 bin) {np.mean(ret):.3f}; HCMV loops {len(hc)}, UI loops {len(ui)}')

# ------------------------------------------------------------------ stage: models
if stage == 'models':
    import statsmodels.formula.api as smf
    G = pd.read_csv(CACHE / 'gene_features.tsv.gz', sep='\t')
    G = G.merge(pd.read_csv(CACHE / 'gene_loops.tsv.gz', sep='\t'), on='gene_id', how='left')
    G['cls'] = G.cls.fillna(0)
    G['log_len'] = np.log10(G.gene_len); G['log_exons'] = np.log2(G.n_exons)
    G['lA_all'] = np.log1p(G.A_T + G.A_N)
    # ---- A: is a large landscape a liability without TEAD1?
    N = G[~G.TEAD1_distal_gene].copy()
    N['alt_bin'] = pd.qcut(N.lA_N.rank(method='first'), 3, labels=['small', 'medium', 'large'])
    log('A. Genes WITHOUT distal TEAD1 elements (n=%d): median dRNA by size of their landscape:' % len(N))
    log(N.groupby('alt_bin', observed=True).dRNA.agg(['size', 'median']).round(3).to_string())
    for form in ('dRNA ~ lA_N + logTPM + prom_ATAC + prom_K27', 'dRNA ~ lA_N + logTPM + prom_ATAC + prom_K27 + cls'):
        m = smf.ols(form, data=N).fit(cov_type='HC3')
        log(f'  {form}: lA_N {m.params["lA_N"]:+.3f} [{m.conf_int().loc["lA_N",0]:+.3f}; {m.conf_int().loc["lA_N",1]:+.3f}] p={m.pvalues["lA_N"]:.1e}')
    # ---- contrast A of H1 and its sensitivity to candidate mediators/confounders
    S = G[(G['T'] == 'small') & G.alt.isin(['high', 'none'])].copy()
    S['manyAlt'] = (S.alt == 'high').astype(int)
    cand = {'A_hub_size': ['lA_all'],
            'B_promoter_change': ['dprom_K27', 'dprom_ATAC', 'dprom_TEAD1'],
            'C_gene_architecture': ['log_len', 'log_exons', 'prom_CpG_oe'],
            'D_loops': ['frac_retained', 'log_cc_ratio'],
            'expression_level': ['logTPM']}
    log('\nGroup differences (small TEAD1 tercile: manyAlt vs TEAD1-only), medians:')
    allc = [c for v in cand.values() for c in v]
    diff = S.groupby('manyAlt')[allc + ['dRNA']].median().T.rename(columns={0: 'TEAD1_only', 1: 'manyAlt'})
    from scipy.stats import mannwhitneyu
    diff['MW_p'] = [mannwhitneyu(S.loc[S.manyAlt == 1, c].dropna(), S.loc[S.manyAlt == 0, c].dropna()).pvalue for c in diff.index]
    log(diff.round(3).to_string())
    log('\nAssociation of each candidate with dRNA among all TEAD1-linked genes (adjusted for TEAD1 terms):')
    T = G[G.TEAD1_distal_gene].copy()
    base_cov = 'dT_dist + dT_prom + prom_T + lA_T + logTPM + prom_ATAC + prom_K27'
    for c in allc:
        if c in ('logTPM',): continue
        m = smf.ols(f'dRNA ~ {c} + {base_cov}', data=T.dropna(subset=[c])).fit(cov_type='HC3')
        log(f'  {c:14s} beta {m.params[c]:+.3f} [{m.conf_int().loc[c,0]:+.3f}; {m.conf_int().loc[c,1]:+.3f}] p={m.pvalues[c]:.1e}')
    base = 'dRNA ~ manyAlt + dT_dist + dT_prom + cls'
    rows = []
    d0 = S.dropna(subset=allc)
    m0 = smf.ols(base, data=d0).fit(cov_type='HC3')
    rows.append(dict(model='M2 (reference)', beta=m0.params['manyAlt'], lo=m0.conf_int().loc['manyAlt', 0], hi=m0.conf_int().loc['manyAlt', 1], p=m0.pvalues['manyAlt'], n=int(m0.nobs)))
    for k, cs in list(cand.items()) + [('ALL', allc)]:
        m = smf.ols(base + ' + ' + ' + '.join(cs), data=d0).fit(cov_type='HC3')
        rows.append(dict(model=f'M2 + {k}', beta=m.params['manyAlt'], lo=m.conf_int().loc['manyAlt', 0], hi=m.conf_int().loc['manyAlt', 1], p=m.pvalues['manyAlt'], n=int(m.nobs)))
    MD = pd.DataFrame(rows); MD['change_vs_ref'] = MD.beta - MD.beta.iloc[0]
    MD.to_csv(OUT / 'H1_effect_after_adjustment.tsv', sep='\t', index=False)
    log('\nH1 effect (small tercile, manyAlt vs TEAD1-only) after adding each candidate (same genes):')
    log(MD.round(3).to_string(index=False))
    G.to_csv(OUT / 'gene_features_and_loops.tsv.gz', sep='\t', index=False)

# ------------------------------------------------------------------ stage: hubslope (A in detail)
if stage == 'hubslope':
    import statsmodels.formula.api as smf
    G = pd.read_csv(OUT / 'gene_features_and_loops.tsv.gz', sep='\t')
    G['ctx'] = np.where(~G.TEAD1_distal_gene, '0_noTEAD1', '1_TEAD1_' + G['T'].astype(str))
    rows = []
    for ctx, d in G.groupby('ctx'):
        cov = 'logTPM + prom_ATAC + prom_K27 + log_len + prom_CpG_oe + cls' + ('' if ctx.startswith('0') else ' + dT_dist + dT_prom + lA_T')
        m = smf.ols(f'dRNA ~ lA_N + {cov}', data=d.dropna(subset=['log_len'])).fit(cov_type='HC3')
        rows.append(dict(context=ctx, n=int(m.nobs), slope_lA_N=m.params['lA_N'], lo=m.conf_int().loc['lA_N', 0], hi=m.conf_int().loc['lA_N', 1], p=m.pvalues['lA_N']))
    HS = pd.DataFrame(rows); HS.to_csv(OUT / 'A_hub_slope_by_context.tsv', sep='\t', index=False)
    log('\nA2. Slope of dRNA on log(1 + non-TEAD1 landscape), by TEAD1 context (adj. expression, promoter, length, CpG, class, TEAD1 terms):')
    log(HS.round(3).to_string(index=False))
    # pooled test: does the non-TEAD1 landscape penalty differ between genes with a small TEAD1 share and genes without TEAD1?
    P = G[(~G.TEAD1_distal_gene) | (G['T'] == 'small')].dropna(subset=['log_len']).copy()
    P['hasT'] = P.TEAD1_distal_gene.astype(int)
    m = smf.ols('dRNA ~ lA_N * hasT + logTPM + prom_ATAC + prom_K27 + log_len + prom_CpG_oe + cls', data=P).fit(cov_type='HC3')
    t = 'lA_N:hasT'
    log(f'  pooled (no-TEAD1 + small-tercile genes): lA_N {m.params["lA_N"]:+.3f}, lA_N×hasTEAD1 {m.params[t]:+.3f} '
        f'[{m.conf_int().loc[t,0]:+.3f}; {m.conf_int().loc[t,1]:+.3f}] p={m.pvalues[t]:.2g}')
    # does the landscape penalty in TEAD1 genes scale with the TEAD1 loss? (H1.1-type interaction, small tercile)
    Sm = G[G['T'] == 'small'].dropna(subset=['log_len'])
    m = smf.ols('dRNA ~ lA_N * dT_dist + dT_prom + lA_T + logTPM + prom_ATAC + prom_K27 + log_len + prom_CpG_oe + cls', data=Sm).fit(cov_type='HC3')
    t = 'lA_N:dT_dist'
    log(f'  small tercile: lA_N×dT_dist {m.params[t]:+.3f} [{m.conf_int().loc[t,0]:+.3f}; {m.conf_int().loc[t,1]:+.3f}] p={m.pvalues[t]:.2g} '
        f'(positive = larger landscape -> stronger dependence on TEAD1 loss)')
    # figure
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 13, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(figsize=(8.5, 5))
    lab = {'0_noTEAD1': 'no TEAD1\nelements', '1_TEAD1_small': 'TEAD1 input\nsmall', '1_TEAD1_medium': 'TEAD1 input\nmedium', '1_TEAD1_large': 'TEAD1 input\nlarge'}
    HS = HS.set_index('context').loc[list(lab)]
    ax.errorbar(range(4), HS.slope_lA_N, yerr=[HS.slope_lA_N - HS.lo, HS.hi - HS.slope_lA_N], fmt='o', ms=10, capsize=6, color='#C0392B', lw=2)
    for i, (k, r) in enumerate(HS.iterrows()): ax.text(i + 0.1, r.slope_lA_N, f'{r.slope_lA_N:+.2f}\n(n={r.n})', va='center', fontsize=10)
    ax.axhline(0, c='k', lw=.8); ax.set_xticks(range(4)); ax.set_xticklabels(list(lab.values()))
    ax.set_ylabel('change in dRNA per unit of\nlog(1 + non-TEAD1 landscape)')
    ax.set_title('Penalty of a large non-TEAD1 landscape, by TEAD1 context', fontsize=13)
    fig.tight_layout(); fig.savefig(OUT / 'fig_A_hub_penalty.png', dpi=200); plt.close(fig)
