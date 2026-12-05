#!/usr/bin/env python3
"""Step 16, A2c - is the GC 'protection' library GC bias? Background windows as the reference, then GC-corrected A2b.

A2b: at matched mock strength distal elements lose ~1.0 log2 more than promoters; matching on strength AND GC shrinks the gap
to ~0.43, and GC predicts retention within both classes. A GC dependence of log2 HCMV/UI is a classic library artefact
(PCR GC bias differs between libraries). Test: the same dependence in BACKGROUND windows far from any ATAC peak or TSS,
where neither enhancer biology nor coactivators act.

  1. 30 000 random windows of 5 kb on chr1-22, X, at least 5 kb from any UI ATAC element (124 043, step 1) and from any RefSeq TSS;
     mean BPM per bp per library, GC from hg19.2bit (windows with > 10 % N dropped).
  2. Per replicate pairing (same split design as A2): y_bg = log2((HCMV_j + ps)/(UI_{1-k} + ps)), ps = 0.002 (background scale);
     LOWESS-like curve: mean y_bg in 25 GC bins; linear slope per 0.1 GC.
  3. Slopes per 0.1 GC in peaks (A2b windows, 1 kb): within distal and within promoters, strength spline as covariate.
  4. Correction: y_peak - curve_bg(GC) (interpolated, centred), then A2b matched comparisons again (strength; strength x GC).

Usage (repo root, after 53 ... 1000):  python3 .../54_a2c_gc_bias.py
"""
from pathlib import Path
import numpy as np, pandas as pd

R = Path('.').resolve(); BW = R / '_data_local' / 'bw'; OUT = R / 'vadim_step16_coactivator_competition' / 'results'
PS_PEAK, PS_BG, WBG, NBG = 0.05, 0.002, 5000, 30000
LIB = {
    'ATAC': dict(UI=['GSM8056975_ATAC_HS68_UI_rep1', 'GSM8056976_ATAC_HS68_UI_rep2'],
                 HCMV=['GSM8056977_ATAC_HS68_HCMV_rep1', 'GSM8056978_ATAC_HS68_HCMV_rep2']),
    'H3K27ac': dict(UI=['GSM8056987_H3K27ac_ChIP_HS68_UI_rep1', 'GSM8056988_H3K27ac_ChIP_HS68_UI_rep2'],
                    HCMV=['GSM8056989_H3K27ac_ChIP_HS68_HCMV_rep1', 'GSM8056990_H3K27ac_ChIP_HS68_HCMV_rep2']),
}
CHRS = [f'chr{c}' for c in list(range(1, 23)) + ['X']]
PAIRS = [(k, j) for k in range(2) for j in range(2)]
rng = np.random.default_rng(54)
REP = OUT / 'report_a2c_gc_bias.txt'; REP.write_text('')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    with open(REP, 'a') as fh: fh.write(s + '\n')

# ------------------------------------------------------------------ background windows
cache = OUT / 'a2c_background_windows.tsv.gz'
libs = [n for d in LIB.values() for v in d.values() for n in v]
try:
    bg = pd.read_csv(cache, sep='\t'); assert all(n in bg for n in libs)
except Exception:
    import pyBigWig, twobitreader
    tb = twobitreader.TwoBitFile(str(BW / 'hg19.2bit'))
    el = pd.read_csv(R / 'vadim_step1_distal_landscape/results/distal_elements_UI.tsv.gz', sep='\t', usecols=['chr', 'start', 'end'])
    rg = pd.read_csv(BW / 'refGene.txt.gz', sep='\t', header=None, usecols=[2, 3, 4, 5], names=['chr', 'strand', 'txS', 'txE'])
    rg['tss'] = np.where(rg.strand == '+', rg.txS, rg.txE)
    bwc = pyBigWig.open(str(BW / f'{libs[0]}.hg19.bw')).chroms()
    size = np.array([bwc[c] for c in CHRS], float)
    excl = {c: np.sort(np.r_[el.loc[el.chr == c, 'start'].to_numpy(), el.loc[el.chr == c, 'end'].to_numpy(),
                             rg.loc[rg.chr == c, 'tss'].to_numpy()]) for c in CHRS}
    rows = []
    while len(rows) < NBG:
        c = CHRS[rng.choice(len(CHRS), p=size / size.sum())]; s = int(rng.integers(10000, bwc[c] - 10000 - WBG)); e = s + WBG
        ex = excl[c]; i = np.searchsorted(ex, s - 5000)
        if i < len(ex) and ex[i] <= e + 5000: continue
        q = tb[c][s:e].upper(); nN = q.count('N')
        if nN > 0.1 * WBG: continue
        rows.append((c, s, e, (q.count('G') + q.count('C')) / (WBG - nN)))
    bg = pd.DataFrame(rows, columns=['chr', 'start', 'end', 'GC'])
    for n in libs:
        b = pyBigWig.open(str(BW / f'{n}.hg19.bw')); out = np.zeros(len(bg))
        for i, (c, s, e) in enumerate(zip(bg.chr, bg.start, bg.end)):   # exact base-weighted sum (checked = intervals sum)
            out[i] = (b.stats(c, int(s), int(e), type='sum', exact=True)[0] or 0.0) / WBG
        b.close(); bg[n] = out; print('  read', n, flush=True)
    bg.to_csv(cache, sep='\t', index=False)
log(f'background windows: {len(bg)} x {WBG} bp, GC median {bg.GC.median():.3f} (IQR {bg.GC.quantile(.25):.3f}-{bg.GC.quantile(.75):.3f})')

pk = pd.read_csv(OUT / 'a2b_w1000_signal.tsv.gz', sep='\t')
isd, isp = (pk.cls == 'distal').to_numpy(), (pk.cls == 'prom_other').to_numpy()
log(f'peaks (1 kb windows): GC median distal {pk.GC[isd].median():.3f}, promoters {pk.GC[isp].median():.3f}')

def bspline(lx, kn, lo, hi):
    from scipy.interpolate import BSpline
    t = np.r_[[lo] * 4, kn, [hi] * 4]; return BSpline.design_matrix(np.clip(lx, lo, hi), t, 3).toarray()

def slope_per01(y, gc, extra=None):
    import statsmodels.api as sm
    X = np.column_stack([gc / 0.1] + ([extra] if extra is not None else [np.ones(len(y))]))
    m = sm.OLS(y, X).fit(cov_type='HC3'); return m.params[0], *m.conf_int()[0]

def matched(y, keys, dm, pm, nmin):
    dd, ww = [], []
    for c0 in np.unique(keys[dm | pm]):
        a, b = dm & (keys == c0), pm & (keys == c0)
        if a.sum() >= nmin and b.sum() >= nmin:
            dd.append(y[a].mean() - y[b].mean()); ww.append(a.sum() * b.sum() / (a.sum() + b.sum()))
    return np.average(dd, weights=ww) if ww else np.nan

gcb = np.linspace(min(bg.GC.min(), pk.GC.min()), max(bg.GC.max(), pk.GC.max()) + 1e-9, 26)
rows, curves = [], []
for assay, d in LIB.items():
    U, H = d['UI'], d['HCMV']
    for (k, j) in PAIRS:
        ok = (bg[U[1 - k]] > 0) & (bg[H[j]] > 0)
        yb = np.log2((bg[H[j]] + PS_BG) / (bg[U[1 - k]] + PS_BG)).to_numpy()[ok]; gb = bg.GC.to_numpy()[ok]
        sb = slope_per01(yb - yb.mean(), gb)
        # binned background curve, centred; bins with >= 50 windows; linear extrapolation beyond
        bi = np.digitize(gb, gcb) - 1; cx, cy = [], []
        for t in range(25):
            m = bi == t
            if m.sum() >= 50: cx.append(np.median(gb[m])); cy.append(yb[m].mean())
        cx, cy = np.array(cx), np.array(cy) - np.mean(yb)
        a1, a0 = np.polyfit(cx, cy, 1)
        curve = lambda g: np.where((g >= cx.min()) & (g <= cx.max()), np.interp(g, cx, cy), a0 + a1 * g)
        for x_, y_ in zip(cx, cy): curves.append(dict(assay=assay, pairing=f'{k}{j}', set='background', GC=x_, y=y_))
        # peaks
        x = pk[U[k]].to_numpy(); lx = np.log(x + PS_PEAK)
        y = np.log2((pk[H[j]] + PS_PEAK) / (pk[U[1 - k]] + PS_PEAK)).to_numpy(); g = pk.GC.to_numpy()
        lo, hi = lx.min(), lx.max(); kn = np.quantile(lx[isd | isp], [0.2, 0.4, 0.6, 0.8])
        import statsmodels.api as sm
        def within(mask, yy):
            X = np.column_stack([g[mask] / 0.1, bspline(lx[mask], kn, lo, hi)]); m = sm.OLS(yy[mask], X).fit(cov_type='HC3')
            return m.params[0], *m.conf_int()[0]
        s_d, s_p = within(isd, y), within(isp, y)
        yc = y - curve(g)
        s_dc, s_pc = within(isd, yc), within(isp, yc)
        e1 = np.quantile(lx[isd | isp], np.linspace(0, 1, 21)); e1[-1] += 1e-9; kb1 = np.digitize(lx, e1)
        e2 = np.quantile(lx[isd | isp], np.linspace(0, 1, 11)); e2[-1] += 1e-9
        f2 = np.quantile(g[isd | isp], np.linspace(0, 1, 6)); f2[-1] += 1e-9
        kb2 = np.digitize(lx, e2) * 10 + np.digitize(g, f2)
        est = {}
        for lab, yy in [('raw', y), ('gc_corrected', yc)]:
            est[lab] = (matched(yy, kb1, isd, isp, 30), matched(yy, kb2, isd, isp, 20))
        boot = {lab: [] for lab in ['s', 'sg']}
        iD, iP = np.where(isd)[0], np.where(isp)[0]
        for _ in range(100):
            ii = np.r_[rng.choice(iD, len(iD)), rng.choice(iP, len(iP))]
            dm = np.r_[np.ones(len(iD), bool), np.zeros(len(iP), bool)]
            boot['s'].append(matched(yc[ii], kb1[ii], dm, ~dm, 30)); boot['sg'].append(matched(yc[ii], kb2[ii], dm, ~dm, 20))
        rows.append(dict(assay=assay, pairing=f'UI{k+1}->HCMV{j+1}', n_bg=int(ok.sum()),
                         slope_bg=sb[0], slope_bg_lo=sb[1], slope_bg_hi=sb[2],
                         slope_distal=s_d[0], slope_distal_lo=s_d[1], slope_distal_hi=s_d[2],
                         slope_prom=s_p[0], slope_prom_lo=s_p[1], slope_prom_hi=s_p[2],
                         slope_distal_corr=s_dc[0], slope_distal_corr_lo=s_dc[1], slope_distal_corr_hi=s_dc[2],
                         slope_prom_corr=s_pc[0], slope_prom_corr_lo=s_pc[1], slope_prom_corr_hi=s_pc[2],
                         gap_strength_raw=est['raw'][0], gap_strength_GC_raw=est['raw'][1],
                         gap_strength_corr=est['gc_corrected'][0],
                         gap_strength_corr_lo=np.nanpercentile(boot['s'], 2.5), gap_strength_corr_hi=np.nanpercentile(boot['s'], 97.5),
                         gap_strength_GC_corr=est['gc_corrected'][1],
                         gap_strength_GC_corr_lo=np.nanpercentile(boot['sg'], 2.5), gap_strength_GC_corr_hi=np.nanpercentile(boot['sg'], 97.5)))
        for setn, msk in [('distal', isd), ('prom_other', isp)]:
            bi = np.digitize(g, gcb) - 1
            for t in range(25):
                m = msk & (bi == t)
                if m.sum() >= 50: curves.append(dict(assay=assay, pairing=f'{k}{j}', set=setn, GC=np.median(g[m]), y=y[m].mean() - y[msk].mean()))
        log(f'  {assay} UI{k+1}->HCMV{j+1} done')
T = pd.DataFrame(rows); T.to_csv(OUT / 'a2c_gc_bias.tsv', sep='\t', index=False)
pd.DataFrame(curves).to_csv(OUT / 'a2c_gc_curves.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
log('\nSlopes of log2 HCMV/UI per +0.1 GC (95% CI, HC3); peaks with a strength spline; gaps = distal - promoter, matched:')
log(T.drop(columns='pairing').groupby('assay').agg(['mean', 'min', 'max']).T.to_string(float_format=lambda v: f'{v:+.3f}'))

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
C = pd.DataFrame(curves)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
col = {'background': '0.3', 'distal': '#b85c00', 'prom_other': '#1f4e79'}
lab = {'background': 'background windows (5 kb, > 5 kb from peaks/TSS)', 'distal': 'distal active (1 kb)', 'prom_other': 'promoters, other (1 kb)'}
for ax, assay in zip(axs, ['H3K27ac', 'ATAC']):
    for s in ['background', 'distal', 'prom_other']:
        q = C[(C.assay == assay) & (C.set == s)].groupby(pd.cut(C.GC, gcb), observed=True).agg(GC=('GC', 'mean'), y=('y', 'mean'), lo=('y', 'min'), hi=('y', 'max'))
        ax.fill_between(q.GC, q.lo, q.hi, color=col[s], alpha=0.15, lw=0); ax.plot(q.GC, q.y, marker='o', ms=3, color=col[s], label=lab[s])
    t = T[T.assay == assay]
    ax.text(0.02, 0.97, f'slope per +0.1 GC: background {t.slope_bg.mean():+.2f}, distal {t.slope_distal.mean():+.2f}, '
            f'promoters {t.slope_prom.mean():+.2f}\nafter background correction: distal {t.slope_distal_corr.mean():+.2f}, '
            f'promoters {t.slope_prom_corr.mean():+.2f}', transform=ax.transAxes, fontsize=7, va='top')
    ax.set_title(assay, fontsize=10); ax.set_xlabel('GC fraction of the window'); ax.axhline(0, color='k', lw=0.6)
axs[0].set_ylabel('log2 HCMV / UI, centred within set'); axs[0].legend(fontsize=7, frameon=False, loc='lower right')
fig.suptitle('A2c. GC dependence of the infection log-ratio in background windows vs peaks (band = range over 4 replicate pairings)', fontsize=9)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(OUT / 'fig_a2c_gc_bias.png', dpi=200); log('wrote fig_a2c_gc_bias.png')
