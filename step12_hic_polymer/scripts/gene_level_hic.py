# Gene-level test: do NHDF Hi-C features (compartment, insulation, viral contact) and TT-seq read-through
# carry the size-of-distal-input penalty (l_sum_cc)? Genes mapped hg19 -> hg38 by Ensembl gene_id (version stripped).
import numpy as np, pandas as pd, statsmodels.api as sm
OUT = 'step12_hic_polymer/results/'; H = OUT + 'hic/'
LOG = open(OUT + 'report_gene_hic.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n')
G = pd.read_csv('vadim_step9_contact_vs_mark/results/genes_contact.tsv.gz', sep='\t')
for c in ['dT_dist', 'dT_prom', 'cls']: G[c] = G[c].fillna(0)
G['ln_win'] = np.log1p(G.n_distal_win); G['gid'] = G.gene_id.str.split('.').str[0]
A = pd.read_csv(OUT + 'hg38_genes_ens110.tsv.gz', sep='\t').rename(columns={'chr': 'chr38', 'strand': 'str38', 'tss': 'tss38', 'tes': 'tes38'})
G = G.merge(A[['gid', 'chr38', 'str38', 'tss38', 'tes38']], on='gid', how='left')
log(f'genes {len(G)}, mapped to hg38 by gene_id {G.tss38.notna().mean():.3f}; same chromosome {(G.chr == G.chr38).mean():.3f}')
G = G[G.tss38.notna() & (G.chr == G.chr38)].copy()

# --- compartments + viral (100 kb) ---
E = pd.read_csv(OUT + 'compartments_100k.tsv.gz', sep='\t')
labs = sorted(c[4:] for c in E if c.startswith('cov_'))
for t in ['72', '96']:
    ls = [l for l in labs if l.startswith('inf' + t)]
    en = []
    for l in ls:
        v, cv = E[f'vir_{l}'], E[f'cov_{l}']
        en.append(np.log2((v / v.sum() + 1e-7) / (cv / cv.sum() + 1e-7)).where(cv > 0))
    E[f'venr{t}'] = pd.concat(en, axis=1).mean(1)
    E[f'VER{t}'] = (E[f'venr{t}'] >= E[f'venr{t}'].quantile(0.9)).astype(float).where(E[f'venr{t}'].notna())
    log(f'viral contacts inf{t}: total host-viral trans ' + ', '.join(f'{l} {E["vir_"+l].sum():.0f}' for l in ls) +
        f'; corr between reps {E[[f"vir_{l}" for l in ls]].corr().iloc[0, -1]:.2f}')
for l in labs:
    if l.startswith('mock'): log(f'  {l}: host-viral trans contacts {E["vir_"+l].sum():.0f} (should be ~0)')
if 'venr72' in E and 'venr96' in E: log(f'corr(venr72, venr96) over bins {E.venr72.corr(E.venr96):.2f}; corr(venr72, E1_mock72) {E.venr72.corr(E.E1_mock72):.2f}')
E['bin'] = (E.start // 100000).astype(int)
G['bin100'] = (G.tss38 // 100000).astype(int)
G = G.merge(E[['chr', 'bin', 'E1_mock72', 'dE1_72', 'dE1_96', 'venr72', 'venr96', 'VER72', 'VER96']].rename(columns={'chr': 'chr38', 'bin': 'bin100'}), on=['chr38', 'bin100'], how='left')

# --- insulation (25 kb), mean over TSS bin +-1 ---
I = None
for l in labs:
    t = pd.read_csv(H + f'ins25k_{l}.tsv.gz', sep='\t').rename(columns={'ins': l})
    I = t if I is None else I.merge(t, on=['chr', 'start'])
def m(cond): return I[[l for l in labs if l.startswith(cond)]].mean(1)
I['ins_mock'] = m('mock72'); I['dIns_72'] = m('inf72') - I.ins_mock; I['dIns_96'] = m('inf96') - I.ins_mock
I['b'] = I.start // 25000
I = I.sort_values(['chr', 'b'])
for c in ['ins_mock', 'dIns_72', 'dIns_96']:
    I[c + '_s'] = I.groupby('chr')[c].transform(lambda x: x.rolling(3, center=True, min_periods=2).mean())
log(f'insulation: corr(dIns_72, dIns_96) {I.dIns_72.corr(I.dIns_96):.2f}; mean dIns_72 {I.dIns_72.mean():+.3f}, dIns_96 {I.dIns_96.mean():+.3f}')
if all(f'{x}_r{r}' in I for x in ['mock72'] for r in (1, 2)):
    log(f'  insulation replicate corr mock72 r1 vs r2 {I.mock72_r1.corr(I.mock72_r2):.2f}; dIns(r1 pair) vs dIns(r2 pair) ' +
        (f'{(I.inf72_r1 - I.mock72_r1).corr(I.inf72_r2 - I.mock72_r2):.2f}' if 'inf72_r2' in I else 'n/a'))
G['b'] = (G.tss38 // 25000).astype(int)
G = G.merge(I[['chr', 'b', 'ins_mock_s', 'dIns_72_s', 'dIns_96_s']].rename(columns={'chr': 'chr38', 'ins_mock_s': 'ins_mock', 'dIns_72_s': 'dIns_72', 'dIns_96_s': 'dIns_96'}), on=['chr38', 'b'], how='left')

# --- read-through ---
R = pd.read_csv(OUT + 'readthrough_genes.tsv.gz', sep='\t')
rc = ['dRT_TT72', 'dRT_TT96', 'dRT_tot72', 'dRT_tot96', 'RT_mock_TT72', 'RT_mock_TT96']
exprTT = R[[c for c in R if c.startswith('TT') and c.endswith('_body')]].min(1) > 0.5
R = R[exprTT]
G = G.merge(R[['gid'] + rc], on='gid', how='left')
G.to_csv(OUT + 'genes_hic_features.tsv.gz', sep='\t', index=False)

BASE = ['logTPM', 'prom_CpG_oe', 'log_len', 'prom_ATAC', 'prom_K27', 'cls']; TE = ['dT_dist', 'dT_prom']
YS = [('dRNA', 'HS68', '72'), ('y_total_72h', 'NHDF tot72', '72'), ('y_total_96h', 'NHDF tot96', '96'), ('y_TT_72h', 'NHDF TT72', '72'), ('y_TT_96h', 'NHDF TT96', '96')]
D = G[G.n_all >= 1].copy()
def fit(d, y, xs):
    d = d[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    return sm.OLS(d[y], sm.add_constant(d[xs])).fit(cov_type='HC3'), len(d)
def f(m, k):
    ci = m.conf_int().loc[k]; return f"{k} {m.params[k]:+.3f} [{ci[0]:+.3f};{ci[1]:+.3f}] p={m.pvalues[k]:.1e}"

log(f'\nGenes with >=1 HiChIP link and hg38 mapping: {len(D)}; with E1 {D.E1_mock72.notna().sum()}, insulation {D.ins_mock.notna().sum()}, viral {D.venr72.notna().sum()}, read-through (TT expressed, clean window) {D.dRT_TT72.notna().sum()}')
log('\n=== Q1. Do large-input genes sit in stronger A, lose more E1/insulation, have more viral contact? ===')
log('Spearman with l_sum_cc (raw) and partial slope of feature on l_sum_cc given BASE (feature z-scored)')
for c in ['E1_mock72', 'dE1_72', 'dE1_96', 'ins_mock', 'dIns_72', 'dIns_96', 'venr72', 'venr96', 'VER72', 'dRT_TT72', 'dRT_TT96']:
    d = D[['l_sum_cc', c] + BASE].replace([np.inf, -np.inf], np.nan).dropna()
    if len(d) < 100: continue
    z = (d[c] - d[c].mean()) / d[c].std()
    mm = sm.OLS(z, sm.add_constant(d[['l_sum_cc'] + BASE])).fit(cov_type='HC3')
    log(f'  {c:10s} n={len(d)} rho={d.l_sum_cc.corr(d[c], method="spearman"):+.3f} | partial slope (SD per unit l_sum_cc) {mm.params["l_sum_cc"]:+.3f} p={mm.pvalues["l_sum_cc"]:.1e}')
log('  (l_sum_cc SD = %.2f)' % D.l_sum_cc.std())

log('\n=== Q2. Does the size penalty shrink with Hi-C features? Same gene set in both models ===')
for y, lab, t in YS:
    HF = ['E1_mock72', f'dE1_{t}', 'ins_mock', f'dIns_{t}', f'venr{t}']
    cols = [y, 'l_sum_cc', 'ln_win'] + TE + BASE + HF
    d = D[cols].replace([np.inf, -np.inf], np.nan).dropna()
    m0, n = fit(d, y, ['l_sum_cc', 'ln_win'] + TE + BASE)
    m1, _ = fit(d, y, ['l_sum_cc', 'ln_win'] + TE + BASE + HF)
    log(f'-- {lab} (Hi-C at {t} h) n={n}')
    log(f'   without Hi-C: {f(m0, "l_sum_cc")}  R2={m0.rsquared:.3f}')
    log(f'   with Hi-C   : {f(m1, "l_sum_cc")}  R2={m1.rsquared:.3f}  change {100*(m1.params["l_sum_cc"]/m0.params["l_sum_cc"]-1):+.0f}%')
    log('     ' + ' | '.join(f(m1, k) for k in HF))
    for k in [f'dE1_{t}', f'venr{t}', f'dIns_{t}', 'E1_mock72']:
        d2 = d.copy(); d2['ix'] = (d2.l_sum_cc - d2.l_sum_cc.mean()) * (d2[k] - d2[k].mean())
        m2, _ = fit(d2, y, ['l_sum_cc', 'ln_win', 'ix'] + TE + BASE + HF)
        log(f'     interaction l_sum_cc x {k}: {f(m2, "ix")}')
    # VER flag instead of continuous
    d3 = D[cols + [f'VER{t}']].replace([np.inf, -np.inf], np.nan).dropna()
    d3['ixV'] = (d3.l_sum_cc - d3.l_sum_cc.mean()) * d3[f'VER{t}']
    m3, _ = fit(d3, y, ['l_sum_cc', 'ln_win', f'VER{t}', 'ixV'] + TE + BASE)
    log(f'     VER{t} flag: {f(m3, f"VER{t}")} | l_sum_cc x VER: {f(m3, "ixV")}')
    # + HiChIP contact change too
    d4 = D[cols + ['dC_gene']].replace([np.inf, -np.inf], np.nan).dropna()
    m4, _ = fit(d4, y, ['l_sum_cc', 'ln_win', 'dC_gene'] + TE + BASE + HF)
    log(f'   with Hi-C + HiChIP dC_gene: {f(m4, "l_sum_cc")} | {f(m4, "dC_gene")}')

log('\n=== Q3. Read-through (TT-seq, 0-50 kb downstream of gene end) ===')
for t in ['72', '96']:
    d = D[[f'dRT_TT{t}', f'dIns_{t}', 'ins_mock', 'l_sum_cc', 'ln_win', f'venr{t}', 'E1_mock72'] + BASE].replace([np.inf, -np.inf], np.nan).dropna()
    log(f'-- t={t} h, n={len(d)}; median dRT {d[f"dRT_TT{t}"].median():+.3f}; rho(dRT, dIns) {d[f"dRT_TT{t}"].corr(d[f"dIns_{t}"], method="spearman"):+.3f}; rho(dRT, l_sum_cc) {d[f"dRT_TT{t}"].corr(d.l_sum_cc, method="spearman"):+.3f}')
    mm = sm.OLS(d[f'dRT_TT{t}'], sm.add_constant(d[[f'dIns_{t}', 'ins_mock', 'l_sum_cc', 'ln_win', f'venr{t}', 'E1_mock72'] + BASE])).fit(cov_type='HC3')
    log('   dRT ~ ' + ' | '.join(f(mm, k) for k in [f'dIns_{t}', 'ins_mock', 'l_sum_cc', f'venr{t}', 'E1_mock72']))
for y, lab, t in YS[1:]:
    tt = t
    cols = [y, 'l_sum_cc', 'ln_win', f'dRT_TT{tt}'] + TE + BASE
    d = D[cols].replace([np.inf, -np.inf], np.nan).dropna()
    m0, n = fit(d, y, ['l_sum_cc', 'ln_win'] + TE + BASE); m1, _ = fit(d, y, ['l_sum_cc', 'ln_win', f'dRT_TT{tt}'] + TE + BASE)
    log(f'-- {lab}: n={n} l_sum_cc without dRT {m0.params["l_sum_cc"]:+.3f}, with dRT {f(m1, "l_sum_cc")} | {f(m1, f"dRT_TT{tt}")}')
