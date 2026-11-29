#!/usr/bin/env python3
"""Step 15a - load the 10x matrix (GSM5029518), compute per-cell QC and viral load; save a compact sparse matrix.
No host-gene response is computed here (only QC and viral load), in line with PREDICTIONS.md.
Usage: python 60_load_qc.py <processed_dir> <out_dir>"""
import sys, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
from pathlib import Path
P, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
genes = pd.read_csv(P / 'genes.tsv', sep='\t', header=None, names=['id', 'symbol'])
bc = pd.read_csv(P / 'barcodes.tsv', header=None, names=['cell_barcode'])
ident = pd.read_csv(P / 'cell_identities.csv')
M = scipy.io.mmread(P / 'matrix.mtx').tocsc().astype(np.float32)          # genes x cells
viral = ~genes.id.str.startswith('ENSG').to_numpy(); mito = genes.symbol.str.startswith('MT-').to_numpy()
tot = np.asarray(M.sum(0)).ravel(); vir = np.asarray(M[viral].sum(0)).ravel()
host = tot - vir; mt = np.asarray(M[mito].sum(0)).ravel()
ngh = np.asarray((M[~viral] > 0).sum(0)).ravel()
C = bc.assign(total_UMI=tot, viral_UMI=vir, host_UMI=host, n_host_genes=ngh, mito_frac=mt / np.maximum(host, 1),
              viral_frac=vir / np.maximum(tot, 1))
C['gemgroup'] = C.cell_barcode.str.split('-').str[1].astype(int)
C = C.merge(ident[['cell_barcode', 'guide_identity', 'number_of_cells', 'good_coverage']], on='cell_barcode', how='left')
C.to_csv(OUT / 'cells_qc.tsv.gz', sep='\t', index=False)
sp.save_npz(OUT / 'matrix_genes_x_cells.npz', M.astype(np.int32))
genes.assign(viral=viral, mito=mito).to_csv(OUT / 'genes.tsv.gz', sep='\t', index=False)
print('cells', len(C), 'genes', len(genes), 'viral genes', viral.sum(), 'mito genes', mito.sum())
print(C[['total_UMI', 'host_UMI', 'n_host_genes', 'mito_frac', 'viral_frac']].describe(percentiles=[.01, .05, .25, .5, .75, .95, .99]).round(3).to_string())
print('\nviral fraction by guide barcode x gemgroup (median, q10, q90, n):')
g = C.groupby(['gemgroup', 'guide_identity']).viral_frac
print(pd.DataFrame({'median': g.median(), 'q10': g.quantile(.1), 'q90': g.quantile(.9), 'n': g.size()}).round(4).to_string())
print('\nshare of cells with viral_frac < 0.001 by gemgroup x guide:')
print(C.assign(low=C.viral_frac < 0.001).groupby(['gemgroup', 'guide_identity']).low.mean().round(3).unstack(0).to_string())
