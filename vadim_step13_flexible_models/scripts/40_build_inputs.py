#!/usr/bin/env python3
"""Step 13 - inputs for flexible models (GBM, element-set network).
Builds (1) a gene table: outcomes (HS68 dRNA shrunk; NHDF unshrunk MLE LFC) + gene/promoter covariates + TEAD1 loss,
and (2) an element table: one row per HiChIP element-gene link with strand-aware signed offset and element features.
Run from the repo root (numpy/pandas only):  python3 vadim_step13_flexible_models/scripts/40_build_inputs.py
"""
from pathlib import Path
import numpy as np, pandas as pd
R = Path('.').resolve(); OUT = R / 'vadim_step13_flexible_models' / 'inputs'; OUT.mkdir(parents=True, exist_ok=True)

G = pd.read_csv(R / 'vadim_step7_h1_mechanism/results/genes_final.tsv.gz', sep='\t')
G = G[np.isfinite(G.dRNA) & (G.n_all >= 1)].copy()
for c in ['dT_dist', 'dT_prom', 'cls']: G[c] = G[c].fillna(0)
N = R / 'vadim_step3_nhdf_external/results/step21_nhdf_de'
for f in ['total_72h', 'total_96h', 'TT_72h', 'TT_96h']:
    d = pd.read_csv(N / f'deseq2_{f}.tsv.gz', sep='\t')[['key', 'log2FC']].drop_duplicates('key')
    G = G.merge(d.rename(columns={'log2FC': f'mle_{f}'}), on='key', how='left')
G['manyAlt'] = (G.group_H2 == 'smallTEAD1_manyAlt').astype(int)
G['h1_set'] = ((G['T'] == 'small') & G.alt.isin(['high', 'none'])).astype(int)
G['lbm'] = np.log10(G.baseMean + 1)
keep = ['gene_id', 'gene_name', 'chr', 'strand', 'gene_tss', 'dRNA', 'y_total_72h', 'y_total_96h', 'y_TT_72h', 'y_TT_96h',
        'mle_total_72h', 'mle_total_96h', 'mle_TT_72h', 'mle_TT_96h',
        'logTPM', 'lbm', 'prom_CpG_oe', 'prom_GC', 'log_len', 'log_exons', 'prom_ATAC', 'prom_K27', 'prom_TEAD1_UI_bw', 'cls',
        'prom_T', 'dT_prom', 'dT_dist', 'dprom_ATAC', 'dprom_K27', 'dprom_TEAD1',
        'n_all', 'n_T', 'n_N', 'abc_TEAD1_share_HiChIP', 'l_sum_cc', 'lA_all', 'n_distal_win', 'manyAlt', 'h1_set', 'group_H2', 'T', 'alt']
G[keep].to_csv(OUT / 'genes.tsv.gz', sep='\t', index=False)

L = pd.read_csv(R / 'vadim_step9_contact_vs_mark/results/links_contact.tsv.gz', sep='\t')
M = pd.read_csv(R / '_data_local/cache/element_motifs.tsv.gz', sep='\t')[['element_id', 'TWIST', 'TCF4', 'TEAD', 'AP1', 'CEBP']]
L = L[L.gene_id.isin(G.gene_id)].merge(M, on='element_id', how='left')
L = L.merge(G[['gene_id', 'strand']], on='gene_id')
mid = (L.start + L.end) / 2
L['offset'] = (mid - L.gene_tss) * np.where(L.strand == '+', 1, -1)          # >0 = downstream (direction of transcription)
L['downstream'] = (L.offset > 0).astype(int)
L['log_dist'] = np.log10(L.offset.abs().clip(lower=2500))
L['log_cc'] = np.log1p(L.cc)
L['TEAD1_peak'] = L.TEAD1_peak.astype(int)
L['dT_obs'] = L.dT.notna().astype(int); L['dT'] = L.dT.fillna(0)
L['n_genes'] = L.groupby('element_id').gene_id.transform('nunique')
L['log_n_genes'] = np.log(L.n_genes)
for c in ['TWIST', 'TCF4', 'TEAD', 'AP1', 'CEBP']: L[c] = L[c].fillna(0).astype(float)
cols = ['gene_id', 'element_id', 'offset', 'downstream', 'log_dist', 'log_cc', 'activity', 'TEAD1_peak', 'dT', 'dT_obs',
        'dATAC', 'dK27', 'dAct', 'dC', 'GC_full', 'CpG_oe', 'TWIST', 'TCF4', 'TEAD', 'AP1', 'CEBP', 'log_n_genes']
E = L[cols].copy()
for c in ['dATAC', 'dK27', 'dAct', 'dC', 'GC_full', 'CpG_oe', 'activity']: E[c] = E[c].fillna(E[c].median())
E.to_csv(OUT / 'elements.tsv.gz', sep='\t', index=False)
print('genes', len(G), 'elements(links)', len(E), 'genes with elements', E.gene_id.nunique())
print('downstream share', E.downstream.mean().round(3), '| median |offset| kb', (E.offset.abs().median() / 1e3).round(0))
