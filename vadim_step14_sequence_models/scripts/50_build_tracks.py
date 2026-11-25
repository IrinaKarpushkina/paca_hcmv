#!/usr/bin/env python3
"""Step 14 - per-gene genomic tracks for sequence models (CNN-BiLSTM, CNN-Transformer).
Window +-500 kb around the TSS in 2 kb bins (500 bins), oriented in the direction of transcription
(index increases downstream; minus-strand genes are flipped). Channels (HS68, pooled GEO bigWigs, hg19):
 0-1 ATAC UI/HCMV, 2-3 H3K27ac UI/HCMV, 4-5 TEAD1 UI/HCMV, 6-7 CTCF UI/HCMV  (log1p of mean signal per bin)
 8-9 HiChIP contact of the TSS 10 kb bin with each bin, UI/HCMV (FitHiChIP loops, q < 0.01; log1p cc)
 10  number of other annotated TSSs in the bin (GENCODE v19 genes)
No element calling, no peak thresholds, no element-gene linking: the model sees raw tracks.
Usage: python 50_build_tracks.py <step13_inputs_dir> <geo_dir> <gencode_gtf> <out.npz>
"""
import sys, gzip, re
from collections import defaultdict
import numpy as np, pandas as pd, pyBigWig

INP, GEO, GTF, OUT = sys.argv[1:5]
HALF, BIN = 500_000, 2_000; NB = 2 * HALF // BIN
G = pd.read_csv(f'{INP}/genes.tsv.gz', sep='\t')
BW = ['GSE254734_ATAC_HS68_UI.pooled', 'GSE254734_ATAC_HS68_HCMV.pooled',
      'GSE254736_H3K27ac_ChIP_HS68_UI.pooled', 'GSE254736_H3K27ac_ChIP_HS68_HCMV.pooled',
      'GSE254736_TEAD1_ChIP_HS68_UI.pooled', 'GSE254736_TEAD1_ChIP_HS68_HCMV.pooled',
      'GSE254736_CTCF_ChIP_HS68_UI.pooled', 'GSE254736_CTCF_ChIP_HS68_HCMV.pooled']
CH = ['ATAC_UI', 'ATAC_HCMV', 'K27_UI', 'K27_HCMV', 'TEAD1_UI', 'TEAD1_HCMV', 'CTCF_UI', 'CTCF_HCMV', 'HiChIP_UI', 'HiChIP_HCMV', 'TSS_other']
X = np.zeros((len(G), NB, len(CH)), np.float32)
starts = (G.gene_tss.values // BIN) * BIN - HALF                    # 2 kb grid; TSS bin at index NB//2
CHROMS = sorted(set(G.chr))

def binned_mean(b, ch, L):
    """Genome-wide 2 kb mean signal of one chromosome (interval value x length, assigned by interval start)."""
    nb = L // BIN + 1; acc = np.zeros(nb)
    iv = b.intervals(ch)
    if iv:
        a = np.array(iv, dtype=float)
        np.add.at(acc, (a[:, 0] // BIN).astype(int), a[:, 2] * (a[:, 1] - a[:, 0]))
    return acc / BIN

for c, name in enumerate(BW):
    b = pyBigWig.open(f'{GEO}/{name}.hg19.bw'); L = b.chroms()
    for ch in CHROMS:
        if ch not in L: continue
        m = np.log1p(binned_mean(b, ch, L[ch])); nb = len(m)
        for i in np.flatnonzero(G.chr.values == ch):
            b0 = starts[i] // BIN
            lo, hi = max(b0, 0), min(b0 + NB, nb)
            X[i, lo - b0:hi - b0, c] = m[lo:hi]
    print('done', name, flush=True)

for c, cond in [(8, 'UI'), (9, 'HCMV')]:
    lp = pd.read_csv(f'{GEO}/GSE254737_H3K27ac_HiChIP_HS68_{cond}_pooled.hg19.loops.tsv.gz', sep='\t')
    lp = lp[(lp['Q-Value_Bias'] < 0.01) & (lp.chr1 == lp.chr2)]
    idx = defaultdict(list)
    for r in lp[['chr1', 's1', 's2', 'cc']].itertuples(index=False):
        idx[(r.chr1, r.s1)].append((r.s2, r.cc)); idx[(r.chr1, r.s2)].append((r.s1, r.cc))
    for i, (ch, tss, s0) in enumerate(zip(G.chr.values, G.gene_tss.values, starts)):
        for oth, cc in idx.get((ch, (tss // 10_000) * 10_000), []):
            a, z = (oth - s0) // BIN, (oth + 10_000 - s0) // BIN
            a, z = max(a, 0), min(z, NB)
            if z > a: X[i, a:z, c] += cc
    X[:, :, c] = np.log1p(X[:, :, c]); print('done loops', cond, flush=True)

tss = defaultdict(list)
with gzip.open(GTF, 'rt') as fh:
    for line in fh:
        if line.startswith('#'): continue
        f = line.split('\t', 9)
        if f[2] != 'gene': continue
        tss[f[0]].append(int(f[3]) if f[6] == '+' else int(f[4]))
tss = {k: np.sort(np.array(v)) for k, v in tss.items()}
for i, (ch, t0, s0) in enumerate(zip(G.chr.values, G.gene_tss.values, starts)):
    t = tss.get(ch, np.array([])); t = t[(t >= s0) & (t < s0 + 2 * HALF) & (np.abs(t - t0) > 1000)]
    np.add.at(X[i, :, 10], ((t - s0) // BIN).astype(int), 1)
print('done TSS', flush=True)

minus = G.strand.values == '-'
X[minus] = X[minus, ::-1, :]                                          # orient: index increases downstream
np.savez_compressed(OUT, X=X, gene_id=G.gene_id.values, channels=np.array(CH))
print('saved', X.shape, 'mean per channel', np.round(X.mean((0, 1)), 3).tolist())
