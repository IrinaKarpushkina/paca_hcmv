#!/usr/bin/env python3
"""Step 16, A2d - CTCF ChIP as an assay control for the A2 strength curve.

A2: in H3K27ac and ATAC, retention (log2 HCMV/UI) FALLS with baseline strength, beyond a count-noise null - the shape of
lost ChIP/Tn5 enrichment (signal mixed with background), which reagent titration by the viral genome would also produce.
CTCF binding does not depend on coactivators. If CTCF ChIP from the same infected cells shows the same strength-dependent
flattening, the A2 curve is a property of ChIP in infected cells (technique or global chromatin change), not of enhancer
biology. If CTCF is flat (curve within the null), the A2 curve is specific to the active-chromatin assays.

Same machinery as A2 (imported from 52_a2_occupancy_curve.py: models M0/M1/M1c/Mmix/Mspl, 5-fold CV by chromosome,
parametric null with negative-binomial noise calibrated per condition, split replicate), on CTCF UI conservative-overlap
peaks, fixed windows summit +/- 250 bp. Controls: GC, CpG o/e, log number of CTCF peaks within +/- 12.5 kb.

Inputs (scp from DANA, job 458208): _data_local/bw/GSM805699[1-4]_CTCF_ChIP_HS68_*.hg19.bw,
_data_local/bw/GSE254736_CTCF_ChIP_HS68_UI.conservative_overlap.hg19.narrowPeak.gz
Usage (repo root):  python3 vadim_step16_coactivator_competition/scripts/56_ctcf_assay_control.py [NNULL=8]
"""
import sys, importlib.util
from pathlib import Path
import numpy as np, pandas as pd

R = Path('.').resolve(); BW = R / '_data_local' / 'bw'; OUT = R / 'vadim_step16_coactivator_competition' / 'results'
spec = importlib.util.spec_from_file_location('a2', R / 'vadim_step16_coactivator_competition/scripts/52_a2_occupancy_curve.py')
a2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(a2)
NNULL = int(sys.argv[1]) if len(sys.argv) > 1 else 8
U = ['GSM8056991_CTCF_ChIP_HS68_UI_rep1', 'GSM8056992_CTCF_ChIP_HS68_UI_rep2']
H = ['GSM8056993_CTCF_ChIP_HS68_HCMV_rep1', 'GSM8056994_CTCF_ChIP_HS68_HCMV_rep2']
PS = a2.PS0; HALF = 250
log = a2.logger(OUT / 'report_a2d_ctcf.txt')

# ------------------------------------------------------------------ peaks + signal (cached)
CACHE = OUT / 'a2d_ctcf_peaks.tsv.gz'
try:
    pk = pd.read_csv(CACHE, sep='\t'); assert all(n in pk for n in U + H)
except Exception:
    import pyBigWig, twobitreader
    np_ = pd.read_csv(BW / 'GSE254736_CTCF_ChIP_HS68_UI.conservative_overlap.hg19.narrowPeak.gz', sep='\t', header=None,
                      usecols=[0, 1, 2, 6, 9], names=['chr', 's', 'e', 'enr', 'summit'])
    np_ = np_[np_.chr.isin(a2.CHRS)].copy()
    np_['mid'] = np.where(np_.summit >= 0, np_.s + np_.summit, (np_.s + np_.e) // 2)
    np_ = np_.sort_values(['chr', 'mid']).drop_duplicates(['chr', 'mid']).reset_index(drop=True)
    pk = pd.DataFrame(dict(chr=np_.chr, start=(np_.mid - HALF).clip(lower=0), end=np_.mid + HALF, enr=np_.enr))
    for n in U + H:
        b = pyBigWig.open(str(BW / f'{n}.hg19.bw'))
        pk[n] = [(b.stats(c, int(s), int(e), type='sum', exact=True)[0] or 0.0) / (e - s) for c, s, e in zip(pk.chr, pk.start, pk.end)]
        b.close(); print('  read', n, flush=True)
    tb = twobitreader.TwoBitFile(str(BW / 'hg19.2bit')); gc, cpg = [], []
    for c, s, e in zip(pk.chr, pk.start, pk.end):
        q = tb[c][int(s):int(e)].upper(); n = max(1, len(q) - q.count('N')); g, cc = q.count('G'), q.count('C')
        gc.append((g + cc) / n); cpg.append(q.count('CG') * n / max(1, g * cc))
    pk['GC'] = gc; pk['CpG_oe'] = cpg
    nb = np.zeros(len(pk), int); mid = ((pk.start + pk.end) // 2).to_numpy()
    for c, idx in pk.groupby('chr').indices.items():
        m = mid[idx]; nb[idx] = np.searchsorted(m, m + 12500, side='right') - np.searchsorted(m, m - 12500) - 1
    pk['log_neigh'] = np.log1p(nb)
    pk.to_csv(CACHE, sep='\t', index=False)
n = len(pk); log(f'A2d CTCF: {n} UI conservative-overlap peaks, windows summit +/- {HALF} bp')
Z = pk[['GC', 'CpG_oe', 'log_neigh']].to_numpy(float); Z = (Z - Z.mean(0)) / Z.std(0)
fold = pk.chr.map(a2.FOLD).to_numpy(); g = np.zeros(n, int); allr = np.ones(n, bool); Lw = (pk.end - pk.start).to_numpy(float)
log(f'reliability of log mock signal between UI replicates: r = {np.corrcoef(np.log(pk[U[0]] + PS), np.log(pk[U[1]] + PS))[0, 1]:.3f}')
log(f'median log2 HCMV/UI over peaks (pooled reps): {np.median(np.log2((pk[H].mean(1) + PS) / (pk[U].mean(1) + PS))):+.3f}')

rows, curves = [], []
for (k, j) in a2.PAIRS:
    x = pk[U[k]].to_numpy(); y = np.log2((pk[H[j]] + PS) / (pk[U[1 - k]] + PS)).to_numpy()
    F = a2.Fitter(y, x, Z, g, PS); p = F.X.shape[1]
    full = {m: F.fit(m, allr) for m in ['M0', 'M1', 'M1c', 'Mmix', 'Mspl']}
    ll = {'M0': a2.cv_ll(F, 'M0', fold, allr), 'Mspl': a2.cv_ll(F, 'Mspl', fold, allr)}
    for m in ['M1', 'M1c', 'Mmix']: ll[m] = a2.cv_ll(F, m, fold, allr, warm=full[m]['th'][p:])
    for m in ['M0', 'M1', 'M1c', 'Mmix', 'Mspl']:
        d = ll[m] - ll['M0']
        rows.append(dict(assay='CTCF', pairing=f'UI{k+1}->HCMV{j+1}', model=m, n=n, npar=full[m]['npar'],
                         d_cvll_vs_M0=d.sum(), d_cvll_vs_M0_se=d.std() * np.sqrt(n), **a2.param_table(m, full[m], p)))
    dec = pd.qcut(np.log(x + PS), 10, labels=False); mb = pd.Series(y).groupby(dec).mean().to_numpy() - y.mean()
    for di in range(10): curves.append(dict(pairing=f'{k}{j}', series='data', decile=di + 1, value=mb[di]))
    log(f'  pairing UI{k+1}->HCMV{j+1} done')
T = pd.DataFrame(rows); T.to_csv(OUT / 'a2d_ctcf_models.tsv', sep='\t', index=False)

SU = [pk[u].to_numpy() * Lw for u in U]; SH = [pk[h].to_numpy() * Lw for h in H]
kU, phU, scU = a2.noise_params(*SU); kH, phH, scH = a2.noise_params(*SH)
muU = (SU[0] + SU[1] * scU) / 2; muH = (SH[0] + SH[1] * scH) / 2; ok = muU > 0; c = np.median(muH[ok] / muU[ok])
log(f'noise: UI kappa {kU:.3g} phi {phU:.3g}; HCMV kappa {kH:.3g} phi {phH:.3g}; kappa ratio {kH / kU:.2f}; global retention c = {c:.3f}')
nul = []
for s in range(NNULL):
    xs = a2.nb_draw(muU, kU, phU) / Lw; uo = a2.nb_draw(muU, kU, phU) / Lw; hs = a2.nb_draw(c * muU, kH, phH) / Lw
    y = np.log2((hs + PS) / (uo + PS)); F = a2.Fitter(y, xs, Z, g, PS); p = F.X.shape[1]
    o1 = F.fit('M1', allr); d = a2.cv_ll(F, 'M1', fold, allr, warm=o1['th'][p:]) - a2.cv_ll(F, 'M0', fold, allr)
    nul.append(dict(sim=s, d_cvll_M1=d.sum(), f=a2.param_table('M1', o1, p)['f']))
    dec = pd.qcut(np.log(xs + PS), 10, labels=False); mb = pd.Series(y).groupby(dec).mean().to_numpy() - y.mean()
    for di in range(10): curves.append(dict(pairing='null', series=f'nullsim{s}', decile=di + 1, value=mb[di]))
N = pd.DataFrame(nul); N.to_csv(OUT / 'a2d_ctcf_null.tsv', sep='\t', index=False)
pd.DataFrame(curves).to_csv(OUT / 'a2d_ctcf_binned.tsv', sep='\t', index=False)

pd.set_option('display.width', 250)
log('\nModels (dCVLL vs M0):'); log(T[['pairing', 'model', 'd_cvll_vs_M0', 'd_cvll_vs_M0_se']].to_string(index=False, float_format=lambda v: f'{v:.1f}'))
m1 = T[T.model == 'M1']; m1c = T[T.model == 'M1c']
log(f'\nM1 f per pairing: {", ".join(f"{v:.2f} [{a:.2f}; {b:.2f}]" for v, a, b in zip(m1.f, m1.f_lo, m1.f_hi))}; null f {N.f.min():.2f}..{N.f.max():.2f}')
log(f'M1 dCVLL: {", ".join(f"{v:.0f}" for v in m1.d_cvll_vs_M0)}; null {N.d_cvll_M1.min():.0f}..{N.d_cvll_M1.max():.0f}')
log(f'M1c dCVLL: {", ".join(f"{v:.1f}" for v in m1c.d_cvll_vs_M0)}; fc {", ".join(f"{v:.3f}" for v in m1c.fc)}')
dd = pd.DataFrame(curves); dat = dd[dd.series == 'data'].groupby('decile').value.mean(); nl = dd[dd.pairing == 'null'].groupby('decile').value.mean()
log(f'decile curve (data):  {" ".join(f"{v:+.2f}" for v in dat)}   span {dat.iloc[0] - dat.iloc[-1]:+.2f}')
log(f'decile curve (null):  {" ".join(f"{v:+.2f}" for v in nl)}   span {nl.iloc[0] - nl.iloc[-1]:+.2f}')

# ------------------------------------------------------------------ figure: three assays side by side
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
for ax, assay in zip(axs, ['H3K27ac', 'ATAC', 'CTCF']):
    if assay == 'CTCF':
        d_ = dd[dd.series == 'data'].groupby('decile').value.agg(['mean', 'min', 'max'])
        n_ = dd[dd.pairing == 'null'].groupby('decile').value.agg(['mean', 'min', 'max'])
        TT = T
    else:
        C = pd.read_csv(OUT / f'a2_{assay}_binned.tsv', sep='\t')
        d_ = C[C.series == 'data'].groupby('decile').value.agg(['mean', 'min', 'max'])
        n_ = C[C.pairing == 'all'].pivot(index='decile', columns='series', values='value').rename(columns={'nullsim': 'mean', 'nullsim_lo': 'min', 'nullsim_hi': 'max'})
        TT = pd.read_csv(OUT / f'a2_{assay}_models.tsv', sep='\t')
    ax.fill_between(n_.index, n_['min'], n_['max'], color='#cde3c5'); ax.plot(n_.index, n_['mean'], color='#3a7d2c', ls=':', label='null: uniform retention + count noise')
    ax.fill_between(d_.index, d_['min'], d_['max'], color='0.85'); ax.plot(d_.index, d_['mean'], color='k', marker='o', ms=3, label='data (split replicate)')
    f1 = TT[TT.model == 'M1'].f
    ax.set_title(f'{assay}: free saturating f = {f1.min():.2f}–{f1.max():.2f}', fontsize=9)
    ax.axhline(0, color='k', lw=0.6); ax.set_xlabel('decile of mock signal')
axs[0].set_ylabel('log2 retention, centred'); axs[0].legend(fontsize=7, frameon=False)
fig.suptitle('A2d. Strength dependence of retention: active-chromatin assays vs CTCF ChIP from the same infected cells '
             '(band = range over 4 replicate pairings)', fontsize=9)
fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(OUT / 'fig_a2d_ctcf_control.png', dpi=200); log('wrote fig_a2d_ctcf_control.png')
