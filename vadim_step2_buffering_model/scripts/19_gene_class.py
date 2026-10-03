"""Step 2d: is the 'many non-TEAD1 elements -> stronger decrease' effect a marker of a gene class?
(1) Fisher enrichment (GO BP 2023, KEGG 2021, Hallmark) of genes with many non-TEAD1 elements vs genes with only
TEAD1 elements: in the small-TEAD1-input tercile (where the effect is robust) and overall.
(2) Add indicator of the top enriched classes as covariate: small-tercile adjusted difference and main-model terms.
(3) Export gene groups (HS68 characteristic) for testing in independent datasets."""
from pathlib import Path
import json, numpy as np, pandas as pd, requests
import statsmodels.formula.api as smf
from scipy.stats import fisher_exact
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P = Path('/l/users/vadim.gvozdev/molecularka_reproduction_20260922'); O = P/'step2_model'; GS = P/'data/genesets'; GS.mkdir(exist_ok=True)
d = pd.read_csv(O/'model_genes_HiChIP.tsv.gz', sep='\t'); d = d[d.dT_dist.notna()].copy(); st = {}
nz = d.loc[d.has_N == 1, 'lA_N'].median()
d['alt'] = np.where(d.has_N == 0, 'none', np.where(d.lA_N <= nz, 'low', 'high'))
d['T'] = pd.qcut(d.lA_T, 3, labels=['small', 'medium', 'large']).astype(str)
def lib(name):
    p = GS/f'{name}.gmt'
    if not p.exists():
        r = requests.get('https://maayanlab.cloud/Enrichr/geneSetLibrary', params={'mode': 'text', 'libraryName': name}, timeout=300)
        r.raise_for_status(); p.write_text(r.text)
    return {f[0]: {x.split(',')[0] for x in f[2:] if x} for f in (l.split('\t') for l in p.read_text().splitlines()) if f}
sets = {}
for L in ['GO_Biological_Process_2023', 'KEGG_2021_Human', 'MSigDB_Hallmark_2020']:
    for k, v in lib(L).items(): sets[f'{L.split("_")[0]}: {k}'] = v
def enrich(tg, cg, tag):
    tg, cg = set(tg), set(cg); rows = []
    for k, v in sets.items():
        a, c = len(tg & v), len(cg & v)
        if a + c < 10: continue
        orr, p = fisher_exact([[a, len(tg) - a], [c, len(cg) - c]])
        rows.append((k, a, len(tg), c, len(cg), orr, p))
    r = pd.DataFrame(rows, columns=['term', 'n_target', 'N_target', 'n_ref', 'N_ref', 'odds_ratio', 'p']).sort_values('p')
    r['FDR'] = np.minimum.accumulate((r.p * len(r) / np.arange(1, len(r) + 1))[::-1])[::-1].clip(upper=1)
    r.to_csv(O/f'geneclass_{tag}.tsv', sep='\t', index=False)
    up, dn = r[(r.FDR < 0.05) & (r.odds_ratio > 1)], r[(r.FDR < 0.05) & (r.odds_ratio < 1)]
    st[f'enrich_{tag}'] = {'N_target': len(tg), 'N_ref': len(cg), 'terms_FDR05_up': int(len(up)), 'terms_FDR05_down': int(len(dn)),
                           'top_up': up.head(10)[['term', 'n_target', 'odds_ratio', 'FDR']].round(4).values.tolist(),
                           'top_down': dn.head(5)[['term', 'n_target', 'odds_ratio', 'FDR']].round(4).values.tolist()}
    return r
s = d[d['T'] == 'small']
r_small = enrich(s[s.alt == 'high'].gene_name, s[s.alt == 'none'].gene_name, 'small_high_vs_none')
r_all = enrich(d[d.alt == 'high'].gene_name, d[d.alt == 'none'].gene_name, 'all_high_vs_none')
top = r_small[(r_small.FDR < 0.05) & (r_small.odds_ratio > 1)].head(5).term.tolist()
if not top: top = r_all[(r_all.FDR < 0.05) & (r_all.odds_ratio > 1)].head(5).term.tolist()
cls = set().union(*[sets[t] for t in top]) if top else set()
d['cls'] = d.gene_name.isin(cls).astype(int); st['class_terms_used'] = top; st['class_genes_in_model'] = int(d.cls.sum())
# (2a) small tercile adjusted difference with / without class
res = {}
for f in ['C(alt, Treatment("none")) + dT_dist + lA_T + logTPM + dT_prom + prom_T + prom_ATAC',
          'C(alt, Treatment("none")) + dT_dist + lA_T + logTPM + dT_prom + prom_T + prom_ATAC + cls',
          'C(alt, Treatment("none")) + dT_dist + lA_T + logTPM + dT_prom + prom_T + prom_ATAC + cls + dA_N']:
    m = smf.ols('dRNA ~ ' + f, d[d['T'] == 'small']).fit(cov_type='HC3'); k = 'C(alt, Treatment("none"))[T.high]'
    res[f.split('prom_ATAC')[1].strip() or 'base'] = [round(float(m.params[k]), 3), [round(float(x), 3) for x in m.conf_int().loc[k]], float(m.pvalues[k])]
st['small_tercile_high_minus_none'] = res
# (2b) main model with class covariate
CONT = ['dT_prom', 'dT_dist', 'lA_T', 'lA_N', 'dA_N', 'logTPM', 'prom_ATAC', 'prom_K27']; mm = d.copy()
for c in CONT: mm[c] = mm[c] - mm[c].mean()
FORM = 'dRNA ~ dT_prom + prom_T + dT_dist + lA_T + lA_N + has_N + dT_dist:lA_N + dA_N + logTPM + prom_ATAC + prom_K27'
for tag, f in [('main', FORM), ('main_plus_class', FORM + ' + cls')]:
    m = smf.ols(f, mm).fit(cov_type='HC3')
    st[tag] = {t: [round(float(m.params[t]), 4), float(m.pvalues[t])] for t in ['dT_dist', 'lA_N', 'has_N', 'dT_dist:lA_N', 'dA_N'] + (['cls'] if 'cls' in f else [])}
    st[tag]['R2'] = round(float(m.rsquared), 4)
# (3) export HS68 characteristic for independent datasets
d['group_H2'] = np.where((d['T'] == 'small') & (d.alt == 'high'), 'smallTEAD1_manyAlt', np.where(d.alt == 'none', 'TEAD1_only', 'other'))
d[['gene_id', 'gene_name', 'T', 'alt', 'group_H2', 'dT_dist', 'dT_prom', 'lA_T', 'lA_N', 'dRNA', 'cls']].to_csv(O/'gene_groups_for_H2.tsv.gz', sep='\t', index=False)
st['H2_groups'] = d.group_H2.value_counts().to_dict()
# figure: top terms
fig, ax = plt.subplots(1, 2, figsize=(13, 5), dpi=200)
for a, r, t in [(ax[0], r_small, 'small TEAD1 input: many non-TEAD1 vs only TEAD1'), (ax[1], r_all, 'all genes: many non-TEAD1 vs only TEAD1')]:
    x = r[r.FDR < 0.05].head(12).iloc[::-1]
    if len(x):
        a.barh([s_[:60] for s_ in x.term], -np.log10(x.FDR), color=['#D9822B' if o > 1 else '#9AA0A6' for o in x.odds_ratio])
    if not len(x): a.text(0.5, 0.5, 'no terms with FDR < 0.05', ha='center', va='center', transform=a.transAxes, color='#333333'); a.set_yticks([])
    a.set_xlabel('−log10 FDR (orange: enriched in many non-TEAD1; grey: in only TEAD1)'); a.set_title(t, loc='left', fontweight='bold', fontsize=9)
    a.tick_params(axis='y', labelsize=7); a.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); fig.savefig(O/'step2d_gene_class.jpg', pil_kwargs={'quality': 92})
(O/'step2d_stats.json').write_text(json.dumps(st, indent=1, default=float)); print(json.dumps(st, indent=1, default=float))
