# Compartments (E1, 100 kb) mock vs infected: replicate agreement, dE1 per bin, saddle strength.
# E1 from recompute_e1.py (phased to pooled mock reference). Saddle (mean O/E, |d|>=200 kb): genome-wide E1 split into 50 quantiles; strength = (AA + BB) / (AB + BA) with top / bottom 10 quantiles (20%).
# Done twice: with each sample's own E1, and with the mock-72h reference E1 for all samples.
import numpy as np, pandas as pd, glob, os
D = 'step12_hic_polymer/results/hic/'; CACHE = '_data_local/cache/hic/'; OUT = 'step12_hic_polymer/results/'
LOG = open(OUT + 'report_compartments.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n')
labs = sorted(os.path.basename(f)[8:-7] for f in glob.glob(D + 'e1_100k_*.tsv.gz'))
E = None
for lab in labs:
    t = pd.read_csv(D + f'e1_100k_{lab}.tsv.gz', sep='\t')[['chr', 'start', 'E1', 'cis_cov', 'viral']]
    t.columns = ['chr', 'start'] + [f'{c}_{lab}' for c in ['E1', 'cov', 'vir']]
    E = t if E is None else E.merge(t, on=['chr', 'start'])
def avg(prefix, cond):
    cs = [f'{prefix}_{l}' for l in labs if l.startswith(cond)]
    return E[cs].mean(1) if cs else None
E['E1_mock72'] = avg('E1', 'mock72'); E['E1_inf72'] = avg('E1', 'inf72'); E['E1_inf96'] = avg('E1', 'inf96')
E['dE1_72'] = E.E1_inf72 - E.E1_mock72; E['dE1_96'] = E.E1_inf96 - E.E1_mock72
log('=== E1 correlations between samples (100 kb bins) ===')
log(E[[f'E1_{l}' for l in labs]].corr().round(3).to_string())
for t in ['72', '96']:
    d = E[['E1_mock72', f'E1_inf{t}']].dropna()
    sw = ((d.E1_mock72 > 0) != (d[f'E1_inf{t}'] > 0)).mean()
    a2b = ((d.E1_mock72 > 0.5) & (d[f'E1_inf{t}'] < -0.5)).mean(); b2a = ((d.E1_mock72 < -0.5) & (d[f'E1_inf{t}'] > 0.5)).mean()
    log(f'inf{t} vs mock72: bins {len(d)}, sign switch {sw:.3f} (strong A->B {a2b:.3f}, B->A {b2a:.3f}); dE1 mean {E["dE1_"+t].mean():+.3f}, sd {E["dE1_"+t].std():.3f}')
    # A gets weaker? regress dE1 on E1_mock
    b = np.polyfit(d.E1_mock72, d[f'E1_inf{t}'] - d.E1_mock72, 1)[0]
    log(f'   slope of dE1 on E1_mock = {b:+.3f} (negative: compartments flatten; regression to mean also contributes)')
if 'E1_mock72_r1' in E and 'E1_mock72_r2' in E:
    d = E[['E1_mock72_r1', 'E1_mock72_r2']].dropna(); rr = d.E1_mock72_r2 - d.E1_mock72_r1
    log(f'replicate noise: sd(mock r2 - r1) {rr.std():.3f}; slope of (r2-r1) on mean {np.polyfit(d.mean(1), rr, 1)[0]:+.3f}')
E.to_csv(OUT + 'compartments_100k.tsv.gz', sep='\t', index=False)

def saddle(lab, e1col, nq=50, ext=10):
    z = np.load(CACHE + f'oe100k_{lab}.npz')
    S = np.zeros((nq, nq)); N = np.zeros((nq, nq))
    allv = E[e1col].dropna().values; q = np.quantile(allv, np.linspace(0, 1, nq + 1))
    for c in E.chr.unique():
        idx = z[f'{c}_idx']; OE = z[f'{c}_oe'].astype(float)
        e = E.loc[E.chr == c, e1col].values
        ei = e[idx]; ok = np.isfinite(ei)
        g = np.clip(np.searchsorted(q, ei[ok], side='right') - 1, 0, nq - 1)
        O = OE[np.ix_(ok, ok)]
        D = np.abs(idx[ok][:, None] - idx[ok][None, :]); O = np.where(D >= 2, O, np.nan)  # drop diagonal +-1
        L = O; m = np.isfinite(L)
        np.add.at(S, (g[:, None].repeat(len(g), 1)[m], g[None, :].repeat(len(g), 0)[m]), L[m])
        np.add.at(N, (g[:, None].repeat(len(g), 1)[m], g[None, :].repeat(len(g), 0)[m]), 1)
    M = S / np.maximum(N, 1)   # arithmetic mean O/E
    AA = M[-ext:, -ext:].mean(); BB = M[:ext, :ext].mean(); AB = (M[:ext, -ext:].mean() + M[-ext:, :ext].mean()) / 2
    return (AA + BB) / (2 * AB), AA, BB, AB, M
log('\n=== Saddle strength (AA+BB)/(2AB), top/bottom 20% ===')
rows = []
for lab in labs:
    s1 = saddle(lab, f'E1_{lab}'); s2 = saddle(lab, 'E1_mock72') if E['E1_mock72'].notna().any() else (np.nan,) * 5
    rows.append((lab, s1[0], s1[1], s1[2], s1[3], s2[0], s2[1], s2[2], s2[3]))
    log(f'{lab:10s} own E1: strength {s1[0]:.3f} (AA {s1[1]:.2f}, BB {s1[2]:.2f}, AB {s1[3]:.2f}) | mock E1: {s2[0]:.3f} (AA {s2[1]:.2f}, BB {s2[2]:.2f}, AB {s2[3]:.2f})')
    np.savetxt(OUT + f'hic/saddle_{lab}.tsv', s1[4], fmt='%.4f', delimiter='\t')
pd.DataFrame(rows, columns=['sample', 'own_strength', 'own_AA', 'own_BB', 'own_AB', 'mock_strength', 'mock_AA', 'mock_BB', 'mock_AB']).to_csv(OUT + 'saddle_strength.tsv', sep='\t', index=False)
