# Recompute E1 (100 kb) from cached O/E matrices with consistent phasing:
#  - correlation of O/E (clipped at the 99.5th percentile, no log: zeros in sparse bins otherwise dominate)
#  - per chromosome arm; mock reference = pooled O/E of mock72 r1+r2, eigenvector among top 3 chosen by |corr| with gene density
#  - every sample (incl. each mock replicate): eigenvector among top 3 chosen by |corr| with the mock reference, sign aligned to it
# Overwrites column E1 in results/hic/e1_100k_<lab>.tsv.gz (old one kept as E1_v1).
import numpy as np, pandas as pd, glob, os
D = 'step12_hic_polymer/results/hic/'; CACHE = '_data_local/cache/hic/'
CEN = dict(chr1=123.4, chr2=93.9, chr3=90.9, chr4=50.0, chr5=48.8, chr6=59.8, chr7=60.1, chr8=45.2, chr9=43.0, chr10=39.8,
           chr11=53.4, chr12=35.5, chr13=17.7, chr14=17.2, chr15=19.0, chr16=36.8, chr17=25.1, chr18=18.5, chr19=26.2,
           chr20=28.1, chr21=12.0, chr22=15.0, chrX=60.6)
R = 100000
G = pd.read_csv('step12_hic_polymer/results/hg38_genes_ens110.tsv.gz', sep='\t'); G = G[G.gene_type == 'protein_coding']
labs = sorted(os.path.basename(f)[7:-4] for f in glob.glob(CACHE + 'oe100k_*.npz'))
Z = {l: np.load(CACHE + f'oe100k_{l}.npz') for l in labs}
T = {l: pd.read_csv(D + f'e1_100k_{l}.tsv.gz', sep='\t') for l in labs}
def dense(l, c, n):
    idx = Z[l][f'{c}_idx']; M = np.full((n, n), np.nan); M[np.ix_(idx, idx)] = Z[l][f'{c}_oe']; return M
def eig3(M, rows):
    X = M[np.ix_(rows, rows)].copy()
    X[~np.isfinite(X)] = np.nanmean(X)
    hi = np.nanpercentile(X, 99.5); X = np.clip(X, 0, hi)
    C = np.corrcoef(X); C[~np.isfinite(C)] = 0
    w, v = np.linalg.eigh(C); return [v[:, -j] for j in (1, 2, 3)]
def corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b); return np.corrcoef(a[ok], b[ok])[0, 1] if ok.sum() > 10 else np.nan
new = {l: {} for l in labs}; ref_all = {}
for c in CEN:
    n = len(T[labs[0]][T[labs[0]].chr == c])
    gd = np.bincount((G[G.chr == c].tss // R).values, minlength=n)[:n].astype(float)
    mocks = [l for l in labs if l.startswith('mock')]
    Ms = {l: dense(l, c, n) for l in labs}
    pool = np.nanmean(np.stack([Ms[l] for l in mocks]), 0)
    ref = np.full(n, np.nan); out = {l: np.full(n, np.nan) for l in labs}
    for arm in (np.arange(n) < CEN[c] * 1e6 / R, np.arange(n) >= CEN[c] * 1e6 / R):
        okm = arm & np.all([np.isfinite(np.diag(Ms[l])) for l in mocks], 0)
        rows = np.where(okm)[0]
        if len(rows) < 20 or np.std(gd[rows]) == 0: continue
        cand = eig3(pool, rows); rr = [abs(corr(e, gd[rows])) for e in cand]
        e = cand[int(np.nanargmax(rr))]; e = e if corr(e, gd[rows]) > 0 else -e
        ref[rows] = e / e.std()
        for l in labs:
            rl = np.where(arm & np.isfinite(np.diag(Ms[l])))[0]
            if len(rl) < 20: continue
            cand = eig3(Ms[l], rl); rr = [abs(corr(x, ref[rl])) for x in cand]
            if not np.isfinite(rr).any(): continue
            x = cand[int(np.nanargmax(rr))]; x = x if corr(x, ref[rl]) > 0 else -x
            out[l][rl] = x / x.std()
    ref_all[c] = ref
    for l in labs: new[l][c] = out[l]
    print(c, 'corr with mock ref: ' + ' '.join(f'{l} {corr(out[l], ref):.2f}' for l in labs), flush=True)
for l in labs:
    t = T[l]
    if 'E1_v1' not in t: t['E1_v1'] = t['E1']
    t['E1'] = np.concatenate([new[l][c] for c in t.chr.unique()])
    t['E1_mockref'] = np.concatenate([ref_all[c] for c in t.chr.unique()])
    t.to_csv(D + f'e1_100k_{l}.tsv.gz', sep='\t', index=False)
print('done')
