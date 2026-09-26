"""Step 2: regression test of distal buffering of TEAD1 loss (implements README section 5 of the shared repo).

Genes: expressed in UI (step 1, TPM >= 0.5) with >= 1 HiChIP-linked active distal TEAD1 element (UI peak) that has a
DiffBind TEAD1 LFC (supp8); TEAD1-only genes included. Genes without links are not in the model.
dRNA: DESeq2 log2FC HCMV vs UI from supp11 (all genes; betaPrior=TRUE -> shrunken).
dTEAD1_dist: ABC-weighted mean of element TEAD1 LFC (supp8) over linked TEAD1 elements.
A_TEAD1 / A_nonTEAD1: summed ABC score (activity x loop contact) of linked elements with / without UI TEAD1 peak.
dA_nonTEAD1: ABC-weighted mean of element activity change, 0.5*(dATAC[supp2 HFF=HS68] + dH3K27ac[supp8]).
Promoter (Irina's definition, recomputed for all genes): gene TSS +/-1 kb; dTEAD1_prom = mean supp8 TEAD1 LFC of
overlapping peaks (0 if none, plus indicator); baseline UI ATAC and H3K27ac BigWig mean.
Model (OLS, HC3 SE, centred continuous predictors):
 dRNA ~ dT_prom + prom_T + dT_dist + lA_T + lA_N + has_N + dT_dist:lA_N + dA_N + logTPM + prom_ATAC + prom_K27
Sensitivity: same model on mixed-landscape genes only; same model with 100-kb window links. Control: non-TEAD1-only genes.
"""
from pathlib import Path
import json, numpy as np, pandas as pd, pyBigWig
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor as vif

P = Path('/l/users/vadim.gvozdev/molecularka_reproduction_20260922'); S1 = P/'step1_landscape'; D = P/'data'; G = D/'geo'
OUT = P/'step2_model'; OUT.mkdir(exist_ok=True); st = {}

def xl(f, sheet): return pd.read_excel(D/f, sheet_name=sheet, engine='openpyxl')
def peaks(df):
    d = df.rename(columns={'seqnames': 'chr', 'Log2FoldChange': 'lfc'})[['chr', 'start', 'end', 'lfc']]
    return d.dropna().sort_values(['chr', 'start'])
def mean_overlap(a, pk):
    """mean lfc of peaks overlapping each interval of a (NaN if none)"""
    out = np.full(len(a), np.nan)
    for c, idx in a.groupby('chr').groups.items():
        p = pk[pk.chr == c]
        if p.empty: continue
        s, e, v = p.start.values, np.maximum.accumulate(p.end.values), p.lfc.values
        cs = np.r_[0, np.cumsum(v)]; x = a.loc[idx]
        lo = np.searchsorted(e, x.start.values, 'right'); hi = np.searchsorted(s, x.end.values, 'left')
        n = hi - lo; ok = n > 0; i = a.index.get_indexer(idx)
        out[i[ok]] = (cs[hi[ok]] - cs[lo[ok]]) / n[ok]
    return out

# ---- differential tables
rna = pd.concat([xl('elife-101578-supp11.xlsx', s) for s in ['DEG', 'Insignificant', 'Low Count']])
rna = rna.rename(columns={'Geneid': 'gene_id', 'log2FoldChange': 'dRNA'})[['gene_id', 'dRNA', 'baseMean', 'padj']].dropna(subset=['dRNA']).drop_duplicates('gene_id')
tead = peaks(xl('elife-101578-supp8.xlsx', 'HCMV_vs_UI_deseq2_TEAD1'))
k27 = peaks(xl('elife-101578-supp8.xlsx', 'HCMV_vs_UI_deseq2_H3K27ac'))
atac = peaks(xl('elife-101578-supp2.xlsx', 'HFF_HCMV_vs_UI_deseq2'))
st.update(rna_genes=len(rna), tead1_peaks=len(tead), h3k27ac_peaks=len(k27), atac_peaks=len(atac))

# ---- element-level changes
el = pd.read_csv(S1/'distal_elements_UI.tsv.gz', sep='\t'); el = el[el.active].reset_index(drop=True)
el['dT'] = mean_overlap(el, tead); el['dK27'] = mean_overlap(el, k27); el['dATAC'] = mean_overlap(el, atac)
st['TEAD1_elements_with_LFC'] = f"{int(el[el.TEAD1_peak].dT.notna().sum())}/{int(el.TEAD1_peak.sum())}"
st['active_elements_missing_dATAC_or_dK27_filled0'] = round(float((el.dATAC.isna() | el.dK27.isna()).mean()), 3)
el['dAct'] = 0.5 * (el.dATAC.fillna(0) + el.dK27.fillna(0))
el[['element_id', 'TEAD1_peak', 'dT', 'dATAC', 'dK27', 'dAct']].to_csv(OUT/'element_changes.tsv.gz', sep='\t', index=False)

# ---- promoter features (Irina's definition, all expressed genes)
gl = pd.read_csv(S1/'gene_landscape.tsv.gz', sep='\t')
pr = pd.DataFrame({'chr': gl.chr, 'start': gl.gene_tss - 1000, 'end': gl.gene_tss + 1001})
gl['dT_prom_raw'] = mean_overlap(pr, tead)
gl['prom_T'] = gl.dT_prom_raw.notna().astype(int); gl['dT_prom'] = gl.dT_prom_raw.fillna(0)
for name, f in [('prom_ATAC', 'GSE254734_ATAC_HS68_UI'), ('prom_K27', 'GSE254736_H3K27ac_ChIP_HS68_UI')]:
    bw = pyBigWig.open(str(G/f'{f}.pooled.hg19.bw'))
    gl[name] = np.log1p([bw.stats(c, max(0, s), e, type='mean')[0] or 0.0 for c, s, e in zip(pr.chr, pr.start, pr.end)]); bw.close()

# ---- gene-level distal predictors
L = pd.read_csv(S1/'element_gene_links.tsv.gz', sep='\t').merge(el[['element_id', 'dT', 'dAct']], on='element_id')
def gene_vars(lk):
    t, n = lk[lk.TEAD1_peak & lk.dT.notna()], lk[~lk.TEAD1_peak]
    g = pd.DataFrame({
        'dT_dist': (t.dT * t.abc_score).groupby(t.gene_id).sum() / t.groupby('gene_id').abc_score.sum(),
        'A_T': lk[lk.TEAD1_peak].groupby('gene_id').abc_score.sum(),
        'A_N': n.groupby('gene_id').abc_score.sum(),
        'dA_N': (n.dAct * n.abc_score).groupby(n.gene_id).sum() / n.groupby('gene_id').abc_score.sum()})
    return g.fillna({'A_T': 0, 'A_N': 0, 'dA_N': 0})
def build(link):
    d = gl.set_index('gene_id').join(gene_vars(L[L.link == link]), how='inner').join(rna.set_index('gene_id'), how='inner')
    d['lA_T'], d['lA_N'] = np.log1p(d.A_T), np.log1p(d.A_N); d['has_N'] = (d.A_N > 0).astype(int)
    d['logTPM'] = np.log2(d.TPM_UI + 0.5)
    return d
FORM = 'dRNA ~ dT_prom + prom_T + dT_dist + lA_T + lA_N + has_N + dT_dist:lA_N + dA_N + logTPM + prom_ATAC + prom_K27'
CONT = ['dT_prom', 'dT_dist', 'lA_T', 'lA_N', 'dA_N', 'logTPM', 'prom_ATAC', 'prom_K27']
def fit(d, tag):
    m = d[d.dT_dist.notna()].copy()
    for c in CONT: m[c] = m[c] - m[c].mean()
    form = FORM if m.has_N.nunique() > 1 else FORM.replace(' + has_N', '')  # constant in mixed-only subset
    r = smf.ols(form, m).fit(cov_type='HC3')
    tab = pd.DataFrame({'beta': r.params, 'se_HC3': r.bse, 'p': r.pvalues, 'ci_low': r.conf_int()[0], 'ci_high': r.conf_int()[1]})
    tab.to_csv(OUT/f'model_{tag}.tsv', sep='\t')
    X = r.model.exog; names = r.model.exog_names
    v = {names[i]: round(float(vif(X, i)), 2) for i in range(1, X.shape[1])}
    st[f'model_{tag}'] = {'N': int(r.nobs), 'R2': round(float(r.rsquared), 4), 'N_TEAD1_only': int((m.has_N == 0).sum()),
                          'interaction_beta': round(float(r.params['dT_dist:lA_N']), 4), 'interaction_p': float(r.pvalues['dT_dist:lA_N']),
                          'dT_dist_beta': round(float(r.params['dT_dist']), 4), 'dT_dist_p': float(r.pvalues['dT_dist']),
                          'lA_N_beta': round(float(r.params['lA_N']), 4), 'lA_N_p': float(r.pvalues['lA_N']), 'max_VIF': max(v.values()), 'VIF': v}
    print(f'== {tag}\n', tab.round(4).to_string(), '\nR2', round(r.rsquared, 4), 'N', int(r.nobs), '\nVIF', v, flush=True)
    return m
main = build('HiChIP'); m_main = fit(main, 'main_HiChIP')
fit(main[main.has_N == 1], 'mixed_only_HiChIP')
fit(build('window100kb'), 'window100kb')
main.reset_index().to_csv(OUT/'model_genes_HiChIP.tsv.gz', sep='\t', index=False)

# ---- control: genes with only non-TEAD1 distal elements
g2 = gl.set_index('gene_id').join(rna.set_index('gene_id'), how='inner')
ctrl = g2[(g2.n_distal_HiChIP > 0) & (g2.n_TEAD1_HiChIP == 0)].dRNA; tg = g2[g2.n_TEAD1_HiChIP > 0].dRNA
from scipy.stats import mannwhitneyu
st['control_nonTEAD1_only'] = {'N': int(len(ctrl)), 'median_dRNA': round(float(ctrl.median()), 3),
                               'TEAD1_genes_N': int(len(tg)), 'TEAD1_genes_median_dRNA': round(float(tg.median()), 3),
                               'MWU_p': float(mannwhitneyu(ctrl, tg).pvalue)}
(OUT/'step2_stats.json').write_text(json.dumps(st, indent=1, default=float)); print(json.dumps(st, indent=1, default=float))
