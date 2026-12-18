# P(s) mock vs infected from hic_features.py output (10 kb bins, cis, autosomes + X).
# P(k) = sum(balanced contacts at offset k) / n valid bin pairs; normalised so that sum over 10 kb..10 Mb = 1.
import numpy as np, pandas as pd, glob, os
D = 'step12_hic_polymer/results/hic/'; OUT = 'step12_hic_polymer/results/'
LOG = open(OUT + 'report_ps.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n')
labs = sorted(os.path.basename(f)[3:-7] for f in glob.glob(D + 'ps_*.tsv.gz'))
P = {}
for lab in labs:
    t = pd.read_csv(D + f'ps_{lab}.tsv.gz', sep='\t')
    a = t.groupby('k')[['raw', 'bal', 'pairs']].sum()
    a = a.loc[1:1000]
    for col in ['raw', 'bal']:
        p = a[col] / a.pairs; p = p / p.sum()
        P[(lab, col)] = p
    log(f'{lab}: cis contacts 10 kb-10 Mb (raw) {a.raw.sum():.3e}; share <50 kb {a.raw.loc[1:4].sum()/a.raw.sum():.3f}, >1 Mb {a.raw.loc[100:].sum()/a.raw.sum():.3f}')
k = np.arange(1, 1001); s = k * 1e4
# log-binned curves and slopes
edges = np.unique(np.round(np.logspace(0, 3, 31)).astype(int))
rows = []
for (lab, col), p in P.items():
    for lo, hi in zip(edges[:-1], edges[1:]):
        rows.append((lab, col, lo * 1e4, hi * 1e4, np.sqrt(lo * hi) * 1e4, p.loc[lo:hi - 1].mean()))
C = pd.DataFrame(rows, columns=['sample', 'norm', 's_lo', 's_hi', 's_mid', 'P'])
C['logP'] = np.log10(C.P); C['logs'] = np.log10(C.s_mid)
C['dlogP'] = C.groupby(['sample', 'norm']).apply(lambda d: pd.Series(np.gradient(d.logP.values, d.logs.values), index=d.index)).reset_index(level=[0, 1], drop=True)
C.to_csv(OUT + 'ps_curves.tsv', sep='\t', index=False)

def slope(p, lo, hi):
    kk = np.arange(lo // 10000, hi // 10000 + 1); y = np.log10(p.loc[kk].values); x = np.log10(kk * 1e4)
    return np.polyfit(x, y, 1)[0]
BANDS = [(10000, 40000), (50000, 200000), (200000, 500000), (500000, 1000000), (1000000, 3000000), (3000000, 10000000)]
log('\n=== Slope of log10 P(s) vs log10 s by band (balanced SCALE; raw in brackets) ===')
log('sample      ' + '  '.join(f'{a/1e3:.0f}-{b/1e3:.0f}kb' for a, b in BANDS) + '   | 50kb-1Mb')
SL = {}
for lab in labs:
    v = [slope(P[(lab, 'bal')], a, b) for a, b in BANDS]; vr = [slope(P[(lab, 'raw')], a, b) for a, b in BANDS]
    m = slope(P[(lab, 'bal')], 50000, 1000000); mr = slope(P[(lab, 'raw')], 50000, 1000000); SL[lab] = (m, mr)
    log(f'{lab:10s}  ' + '  '.join(f'{x:+.3f}[{y:+.3f}]' for x, y in zip(v, vr)) + f'   | {m:+.3f} [{mr:+.3f}]')
# peak of the log-derivative between 30 kb and 2 Mb (local maximum of slope = loop-size shoulder)
log('\n=== Log-derivative of P(s): position of the maximum (least negative slope) in 30 kb-3 Mb ===')
for lab in labs:
    d = C[(C['sample'] == lab) & (C.norm == 'bal') & (C.s_mid > 3e4) & (C.s_mid < 3e6)]
    i = d.dlogP.idxmax(); log(f'{lab:10s} peak at s={d.loc[i, "s_mid"]/1e3:.0f} kb, slope {d.loc[i, "dlogP"]:+.3f}')
# infected / mock ratio by band (HiChIP-like bands)
pairs = [(i, m) for i in labs if i.startswith('inf') for m in labs if m.startswith('mock')]
HB = [(10000, 49999), (50000, 199999), (200000, 499999), (500000, 999999), (1000000, 10000000)]
log('\n=== log2 P_inf / P_mock by distance band (balanced; shape-normalised) ===')
log('pair                      ' + '  '.join(f'{a/1e3:.0f}-{(b+1)/1e3:.0f}kb' for a, b in HB))
for i, m in pairs:
    r = np.log2(P[(i, 'bal')] / P[(m, 'bal')])
    v = [r.loc[a // 10000:b // 10000].mean() for a, b in HB]
    log(f'{i+" / "+m:25s} ' + '  '.join(f'{x:+.3f}' for x in v))
log('\nHiChIP (step 12 test 1) for comparison: median link dC <50 kb +0.17, 50-200 -0.22, 200-500 -0.50, >500 -0.82 (raw); slope -0.46..-0.61 log2 per 10x')
for i, m in pairs:
    r = np.log2(P[(i, 'bal')] / P[(m, 'bal')]).loc[5:100]
    b = np.polyfit(np.log10(r.index.values * 1e4), r.values, 1)[0]
    log(f'{i} / {m}: slope of log2 ratio vs log10 s in 50 kb-1 Mb = {b:+.3f} log2 per 10x')
# replicate consistency for mock and infected 72 h
for a in ['mock72', 'inf72', 'inf96']:
    if f'{a}_r1' in labs and f'{a}_r2' in labs:
        log(f'{a}: slope 50kb-1Mb r1 {SL[a+"_r1"][0]:+.3f}, r2 {SL[a+"_r2"][0]:+.3f}')
