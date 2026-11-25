# Link-level check: Hi-C (NHDF) contact change at the HS68 HiChIP enhancer-promoter links (step 9).
# hg38 placement: element = hg38 TSS (by gene_id) + (element_mid - TSS) from hg19 (local offsets are preserved by liftOver
# except across rearranged regions; links whose hg38 offset crosses a chromosome end are dropped).
# Contact = raw counts summed over the 3x3 neighbourhood of 10 kb bins (like raw9 for HiChIP), CPM of cis 10 kb-10 Mb.
import numpy as np, pandas as pd, hicstraw, statsmodels.api as sm
OUT = 'step12_hic_polymer/results/'
S = {'mock72_r1': 'GSM8693337_HiC01', 'mock72_r2': 'GSM8693341_HiC05', 'inf72_r1': 'GSM8693338_HiC02',
     'inf72_r2': 'GSM8693342_HiC06', 'inf96_r1': 'GSM8693349_HiC15', 'inf96_r2': 'GSM8693350_HiC16'}
L = pd.read_csv('vadim_step9_contact_vs_mark/results/links_contact.tsv.gz', sep='\t',
                usecols=['gene_id', 'element_id', 'chr', 'start', 'end', 'distance', 'gene_tss', 'dC', 'dC_kr', 'dK27', 'dATAC', 'raw9_UI', 'raw9_HCMV'])
A = pd.read_csv(OUT + 'hg38_genes_ens110.tsv.gz', sep='\t')[['gid', 'chr', 'tss']].rename(columns={'chr': 'chr38', 'tss': 'tss38'})
L['gid'] = L.gene_id.str.split('.').str[0]
L = L.merge(A, on='gid'); L = L[L.chr == L.chr38].copy()
L['off'] = (L.start + L.end) // 2 - L.gene_tss
L['el38'] = L.tss38 + L.off
R = 10000
L['tb'] = L.tss38 // R; L['eb'] = L.el38 // R
L = L[(L.eb >= 1) & ((L.eb - L.tb).abs() >= 2)]
print('links', len(L), flush=True)
TOT = {}
for lab in S:
    p = pd.read_csv(OUT + f'hic/ps_{lab}.tsv.gz', sep='\t'); TOT[lab] = p[(p.k >= 1)].raw.sum()
for lab, f in S.items():
    h = hicstraw.HiCFile(f'_data_local/geo/GSE284783/{f}.hic')
    vals = np.zeros(len(L)); pos = {i: k for k, i in enumerate(L.index)}
    for c, d in L.groupby('chr'):
        m = h.getMatrixZoomData(c, c, 'observed', 'NONE', 'BP', R)
        for tb, dd in d.groupby('tb'):
            lo = min(dd.eb.min(), tb) - 1; hi = max(dd.eb.max(), tb) + 1
            M = np.asarray(m.getRecordsAsMatrix(int((tb - 1) * R), int((tb + 1) * R), int(max(lo, 0) * R), int(hi * R)), float)
            for i, r in dd.iterrows():
                j = r.eb - max(lo, 0)
                vals[pos[i]] = M[:, max(j - 1, 0):j + 2].sum() if M.size else 0
    L[f'hic_{lab}'] = vals
    print(lab, 'median 3x3 count', np.median(vals), flush=True)
for lab in S: L[f'cpm_{lab}'] = L[f'hic_{lab}'] / TOT[lab] * 1e6
L['m72'] = L[['cpm_mock72_r1', 'cpm_mock72_r2']].mean(1)
eps = 0.5 * np.median([1e6 / TOT[l] for l in S])  # half a read in CPM units
for t in ['72', '96']:
    L[f'dH_{t}'] = np.log2((L[[f'cpm_inf{t}_r1', f'cpm_inf{t}_r2']].mean(1) + eps) / (L.m72 + eps))
# distance-expected change from genome-wide P(s) (raw, shape-normalised by cis total), per link distance
def ps(lab):
    p = pd.read_csv(OUT + f'hic/ps_{lab}.tsv.gz', sep='\t').groupby('k')[['raw', 'pairs']].sum()
    return (p.raw / p.pairs) / TOT[lab]
pm = (ps('mock72_r1') + ps('mock72_r2')) / 2
for t in ['72', '96']:
    pi = (ps(f'inf{t}_r1') + ps(f'inf{t}_r2')) / 2
    k = (L.eb - L.tb).abs().clip(upper=1000)
    L[f'dH_exp_{t}'] = np.log2(pi.reindex(k).values / pm.reindex(k).values)
    L[f'dH_obsexp_{t}'] = L[f'dH_{t}'] - L[f'dH_exp_{t}']
L['dist38'] = (L.el38 - L.tss38).abs()
L.to_csv(OUT + 'links_hic.tsv.gz', sep='\t', index=False)

LOG = open(OUT + 'report_links_hic.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n')
log(f'Links placed in hg38: {len(L)}; median Hi-C 3x3 count mock72 r1 {L.hic_mock72_r1.median():.0f}, r2 {L.hic_mock72_r2.median():.0f}; links with >=10 reads in pooled mock: {((L.hic_mock72_r1 + L.hic_mock72_r2) >= 10).mean():.2f}')
L['bin'] = pd.cut(L.distance, [0, 50000, 200000, 500000, 1e9], labels=['<50kb', '50-200kb', '200-500kb', '>500kb'])
for t in ['72', '96']:
    log(f'\n=== Hi-C contact change at HiChIP links, inf{t} vs mock72 (log2 CPM) ===')
    g = L.groupby('bin', observed=True).agg(n=('dC', 'size'), HiChIP_dC=('dC', 'median'), HiChIP_dC_kr=('dC_kr', 'median'),
                                          HiC_dH=(f'dH_{t}', 'median'), HiC_expected=(f'dH_exp_{t}', 'median'), HiC_obs_minus_exp=(f'dH_obsexp_{t}', 'median'))
    log(g.round(3).to_string())
    for y in [f'dH_{t}', f'dH_obsexp_{t}']:
        d = L[[y, 'distance', 'dK27', 'dATAC', 'gene_id']].dropna(); d['ld'] = np.log10(d.distance)
        m = sm.OLS(d[y], sm.add_constant(d[['ld']])).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(d.gene_id)[0]})
        m2 = sm.OLS(d[y], sm.add_constant(d[['ld', 'dK27', 'dATAC']])).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(d.gene_id)[0]})
        log(f'  {y}: slope per 10x distance {m.params.ld:+.3f} [{m.conf_int().loc["ld"][0]:+.3f};{m.conf_int().loc["ld"][1]:+.3f}]; + own dK27/dATAC {m2.params.ld:+.3f}; dK27 {m2.params.dK27:+.3f} p={m2.pvalues.dK27:.1e}')
    d = L[['dC', f'dH_{t}', f'dH_obsexp_{t}']].dropna()
    log(f'  corr(HiChIP dC, Hi-C dH) over links: pearson {d.dC.corr(d[f"dH_{t}"]):.3f}, spearman {d.dC.corr(d[f"dH_{t}"], method="spearman"):.3f}; with obs-exp {d.dC.corr(d[f"dH_obsexp_{t}"], method="spearman"):.3f}')
    hi = L[(L.hic_mock72_r1 + L.hic_mock72_r2) >= 20]
    log(f'  well-covered links (>=20 mock reads, n={len(hi)}): spearman(dC, dH) {hi.dC.corr(hi[f"dH_{t}"], method="spearman"):.3f}; median dH by bin ' +
        ', '.join(f'{b} {v:+.3f}' for b, v in hi.groupby('bin', observed=True)[f'dH_{t}'].median().items()))
# gene-level Hi-C contact change (contact-weighted mean over links, weights = mock CPM)
gg = L.assign(w=L.m72 + eps).groupby('gene_id').apply(lambda d: pd.Series({
    'dH_gene_72': np.average(d.dH_72, weights=d.w), 'dH_gene_96': np.average(d.dH_96, weights=d.w),
    'dHoe_gene_72': np.average(d.dH_obsexp_72, weights=d.w), 'dHoe_gene_96': np.average(d.dH_obsexp_96, weights=d.w)}))
gg.to_csv(OUT + 'genes_dH_hic.tsv.gz', sep='\t')
