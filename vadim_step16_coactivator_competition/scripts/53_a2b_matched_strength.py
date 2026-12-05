#!/usr/bin/env python3
"""Step 16, A2b - distal elements vs promoters at MATCHED mock strength.

A2: retention falls with baseline strength (strong peaks lose more), a shape that reagent titration by the viral genome
(antibody / Tn5 spent on viral chromatin -> loss of enrichment) would also produce. Promoters are strong peaks, yet in A1
they lose least. If distal elements still lose more than promoters AT EQUAL MOCK STRENGTH, the distal-specific loss is not
a consequence of strength, and not of a strength-dependent assay artefact that acts on all peaks alike.

Geometry: windows of the SAME width W centred on the distal element midpoint and on the TSS (W = 1000 and 2000 bp),
so that mean BPM per bp is comparable between classes (A1 used ATAC-peak bounds vs TSS +/- 1 kb).

Per assay and per replicate pairing (x from UI k, y = HCMV j vs the OTHER UI replicate, as in A2):
  * coarsened matching: 20 equal-count bins of log mock signal on pooled distal + other promoters; bins with >= 30 of each;
    matched difference = weighted mean over bins of (mean y distal - mean y promoter), weight n_d n_p / (n_d + n_p);
    95% CI by element bootstrap (B = 300) within class;
  * regression: y ~ distal + HK promoter + cubic B-spline(log x) + GC, on the common support, HC3 SE.
Unmatched class difference is reported alongside.

Usage (repo root):  python3 .../53_a2b_matched_strength.py 1000
                    python3 .../53_a2b_matched_strength.py 2000
                    python3 .../53_a2b_matched_strength.py figure
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

R = Path('.').resolve(); BW = R / '_data_local' / 'bw'
OUT = R / 'vadim_step16_coactivator_competition' / 'results'
PS = 0.05; B = 300
LIB = {
    'ATAC': dict(UI=['GSM8056975_ATAC_HS68_UI_rep1', 'GSM8056976_ATAC_HS68_UI_rep2'],
                 HCMV=['GSM8056977_ATAC_HS68_HCMV_rep1', 'GSM8056978_ATAC_HS68_HCMV_rep2']),
    'H3K27ac': dict(UI=['GSM8056987_H3K27ac_ChIP_HS68_UI_rep1', 'GSM8056988_H3K27ac_ChIP_HS68_UI_rep2'],
                    HCMV=['GSM8056989_H3K27ac_ChIP_HS68_HCMV_rep1', 'GSM8056990_H3K27ac_ChIP_HS68_HCMV_rep2']),
}
CHR = {f'chr{c}' for c in list(range(1, 23)) + ['X']}
PAIRS = [(k, j) for k in range(2) for j in range(2)]
rng = np.random.default_rng(162)

def regions(W):
    el = pd.read_csv(OUT / 'a1_distal_per_rep.tsv.gz', sep='\t', usecols=['element_id', 'chr', 'start', 'end'])
    d = pd.DataFrame(dict(chr=el.chr, mid=(el.start + el.end) // 2, cls='distal', id=el.element_id))
    rg = pd.read_csv(BW / 'refGene.txt.gz', sep='\t', header=None, usecols=[1, 2, 3, 4, 5, 12],
                     names=['tx', 'chr', 'strand', 'txS', 'txE', 'gene'])
    rg = rg[rg.tx.str.startswith('NM_') & rg.chr.isin(CHR)]
    rg['tss'] = np.where(rg.strand == '+', rg.txS, rg.txE)
    hk = pd.read_csv(R / '_data_local/ext/HRT_Atlas_Housekeeping_GenesHuman.csv', sep=';')
    hk_tx = set(hk.Refseq.dropna()); hk_gene = set(hk['Gene.name'].dropna())
    rg['hk'] = rg.tx.str.split('.').str[0].isin(hk_tx)
    rg = rg.sort_values(['gene', 'hk'], ascending=[True, False]).drop_duplicates('gene')
    p = pd.DataFrame(dict(chr=rg.chr, mid=rg.tss, cls=np.where(rg.gene.isin(hk_gene), 'prom_HK', 'prom_other'), id=rg.gene))
    reg = pd.concat([d, p], ignore_index=True)
    reg['start'] = (reg.mid - W // 2).clip(lower=0); reg['end'] = reg.mid + W // 2
    return reg.sort_values(['chr', 'start']).reset_index(drop=True)

def read_signal(W):
    cache = OUT / f'a2b_w{W}_signal.tsv.gz'
    if cache.exists():
        try:
            s = pd.read_csv(cache, sep='\t')
            if all(n in s for d in LIB.values() for v in d.values() for n in v) and 'GC' in s: return s
        except Exception: pass
    import pyBigWig, twobitreader
    reg = regions(W); L = (reg.end - reg.start).to_numpy()
    for d in LIB.values():
        for n in d['UI'] + d['HCMV']:
            b = pyBigWig.open(str(BW / f'{n}.hg19.bw')); out = np.zeros(len(reg)); ch = b.chroms()
            for i, (c, s, e) in enumerate(zip(reg.chr, reg.start, reg.end)):
                e = min(int(e), ch.get(c, 0))
                iv = b.intervals(c, int(s), e) if e > s else None
                out[i] = sum(v * (min(e, ie) - max(s, is_)) for is_, ie, v in (iv or []))
            b.close(); reg[n] = out / L; print('  read', n, flush=True)
    tb = twobitreader.TwoBitFile(str(BW / 'hg19.2bit')); gc = []
    for c, s, e in zip(reg.chr, reg.start, reg.end):
        q = tb[c][int(s):int(e)].upper(); n = max(1, len(q) - q.count('N')); gc.append((q.count('G') + q.count('C')) / n)
    reg['GC'] = gc
    reg.to_csv(cache, sep='\t', index=False); return reg

def bspline(lx, lo, hi, kn):
    from scipy.interpolate import BSpline
    t = np.r_[[lo] * 4, kn, [hi] * 4]
    return BSpline.design_matrix(np.clip(lx, lo, hi), t, 3).toarray()

def matched(y, lx, isd, isp):
    pool = isd | isp; edges = np.quantile(lx[pool], np.linspace(0, 1, 21)); edges[-1] += 1e-9
    b = np.digitize(lx, edges) - 1
    diffs, ws, rows = [], [], []
    for k in range(20):
        md, mp = isd & (b == k), isp & (b == k)
        if md.sum() >= 30 and mp.sum() >= 30:
            w = md.sum() * mp.sum() / (md.sum() + mp.sum())
            diffs.append(y[md].mean() - y[mp].mean()); ws.append(w)
    return (np.average(diffs, weights=ws) if ws else np.nan), len(ws), b, edges

def fit_window(W):
    import statsmodels.api as sm
    S = read_signal(W); cls = S.cls.to_numpy()
    isd, isp, ish = cls == 'distal', cls == 'prom_other', cls == 'prom_HK'
    rows, curves = [], []
    for assay, d in LIB.items():
        U, H = d['UI'], d['HCMV']
        for (k, j) in PAIRS:
            x = S[U[k]].to_numpy(); lx = np.log(x + PS)
            y = np.log2((S[H[j]].to_numpy() + PS) / (S[U[1 - k]].to_numpy() + PS))
            est, nb, b, edges = matched(y, lx, isd, isp)
            bt = []
            iD, iP = np.where(isd)[0], np.where(isp)[0]
            for _ in range(B):
                ii = np.r_[rng.choice(iD, len(iD)), rng.choice(iP, len(iP))]
                mm = np.zeros(len(y), bool); yy = y[ii]; ll = lx[ii]
                bt.append(matched(yy, ll, np.r_[np.ones(len(iD), bool), np.zeros(len(iP), bool)],
                                  np.r_[np.zeros(len(iD), bool), np.ones(len(iP), bool)])[0])
            lo, hi = np.nanpercentile(bt, [2.5, 97.5])
            # common support for the regression: bins used in matching
            used = np.zeros(len(y), bool)
            for kk in range(20):
                if (isd & (b == kk)).sum() >= 30 and (isp & (b == kk)).sum() >= 30: used |= (b == kk)
            cs = used & (isd | isp | ish)
            lo_, hi_ = lx[cs].min(), lx[cs].max(); kn = np.quantile(lx[cs], [0.2, 0.4, 0.6, 0.8])
            gcz = (S.GC.to_numpy() - S.GC[cs].mean()) / S.GC[cs].std()
            Xs = bspline(lx[cs], lo_, hi_, kn)
            Xr = np.column_stack([isd[cs], ish[cs], gcz[cs], Xs]).astype(float)
            m = sm.OLS(y[cs], Xr).fit(cov_type='HC3')
            Xr2 = np.column_stack([isd[cs], ish[cs], Xs]).astype(float); m2 = sm.OLS(y[cs], Xr2).fit(cov_type='HC3')
            # joint matching on strength (10 bins) x GC (5 bins), cells with >= 20 of each class
            gcv = S.GC.to_numpy(); pool = isd | isp
            e1 = np.quantile(lx[pool], np.linspace(0, 1, 11)); e1[-1] += 1e-9
            e2 = np.quantile(gcv[pool], np.linspace(0, 1, 6)); e2[-1] += 1e-9
            cell = (np.digitize(lx, e1) - 1) * 10 + (np.digitize(gcv, e2) - 1)
            def m2d(yv, cl, dmask, pmask):
                dd, ww, nd_ = [], [], 0
                for c0 in np.unique(cl[dmask | pmask]):
                    a_, b_ = dmask & (cl == c0), pmask & (cl == c0)
                    if a_.sum() >= 20 and b_.sum() >= 20:
                        dd.append(yv[a_].mean() - yv[b_].mean()); ww.append(a_.sum() * b_.sum() / (a_.sum() + b_.sum())); nd_ += a_.sum()
                return (np.average(dd, weights=ww) if ww else np.nan), len(ww), nd_
            est2, nc2, nd2 = m2d(y, cell, isd, isp)
            bt2 = []
            for _ in range(100):
                ii = np.r_[rng.choice(iD, len(iD)), rng.choice(iP, len(iP))]
                bt2.append(m2d(y[ii], cell[ii], np.r_[np.ones(len(iD), bool), np.zeros(len(iP), bool)],
                               np.r_[np.zeros(len(iD), bool), np.ones(len(iP), bool)])[0])
            lo2, hi2 = np.nanpercentile(bt2, [2.5, 97.5])
            # GC slope within each class (per SD of GC), strength spline as covariate
            gslope = {}
            for cname, msk in [('distal', isd & cs), ('prom', isp & cs)]:
                mg = sm.OLS(y[msk], np.column_stack([gcz[msk], bspline(lx[msk], lo_, hi_, kn)])).fit(cov_type='HC3')
                gslope[cname] = (mg.params[0], *mg.conf_int()[0])
            rows.append(dict(W=W, assay=assay, pairing=f'UI{k+1}->HCMV{j+1}', n_bins=nb,
                             matched_strength_GC=est2, matched_strength_GC_lo=lo2, matched_strength_GC_hi=hi2,
                             n_cells_2d=nc2, n_distal_2d=int(nd2),
                             GC_slope_distal=gslope['distal'][0], GC_slope_distal_lo=gslope['distal'][1], GC_slope_distal_hi=gslope['distal'][2],
                             GC_slope_prom=gslope['prom'][0], GC_slope_prom_lo=gslope['prom'][1], GC_slope_prom_hi=gslope['prom'][2],
                             n_distal_cs=int((cs & isd).sum()), n_prom_cs=int((cs & isp).sum()),
                             unmatched=y[isd].mean() - y[isp].mean(), matched=est, matched_lo=lo, matched_hi=hi,
                             reg_distal=m.params[0], reg_distal_lo=m.conf_int()[0, 0], reg_distal_hi=m.conf_int()[0, 1],
                             reg_HK=m.params[1], reg_HK_lo=m.conf_int()[1, 0], reg_HK_hi=m.conf_int()[1, 1],
                             reg_distal_noGC=m2.params[0], reg_distal_noGC_lo=m2.conf_int()[0, 0], reg_distal_noGC_hi=m2.conf_int()[0, 1],
                             med_lx_distal=np.median(lx[isd]), med_lx_prom=np.median(lx[isp])))
            for cname, msk in [('distal', isd), ('prom_other', isp), ('prom_HK', ish)]:
                for kk in range(20):
                    mm = msk & (b == kk)
                    if mm.sum() >= 30:
                        curves.append(dict(W=W, assay=assay, pairing=f'{k}{j}', cls=cname, bin=kk,
                                           lx_mid=np.median(lx[mm]), y=y[mm].mean(), se=y[mm].std() / np.sqrt(mm.sum()), n=int(mm.sum())))
            print(f'  {assay} UI{k+1}->HCMV{j+1}: matched {est:+.3f} [{lo:+.3f}; {hi:+.3f}], unmatched {rows[-1]["unmatched"]:+.3f}, '
                  f'regression {m.params[0]:+.3f}', flush=True)
    T = pd.DataFrame(rows); T.to_csv(OUT / f'a2b_w{W}_matched.tsv', sep='\t', index=False)
    pd.DataFrame(curves).to_csv(OUT / f'a2b_w{W}_curves.tsv', sep='\t', index=False)
    rep = OUT / f'report_a2b_w{W}.txt'
    with open(rep, 'w') as fh:
        fh.write(T.to_string(index=False, float_format=lambda v: f'{v:+.3f}') + '\n')
    print(T.groupby('assay')[['unmatched', 'matched', 'matched_lo', 'matched_hi', 'matched_strength_GC', 'matched_strength_GC_lo',
                              'matched_strength_GC_hi', 'n_cells_2d', 'n_distal_2d', 'reg_distal', 'reg_distal_lo', 'reg_distal_hi',
                              'reg_HK', 'reg_distal_noGC', 'GC_slope_distal', 'GC_slope_distal_lo', 'GC_slope_distal_hi',
                              'GC_slope_prom', 'GC_slope_prom_lo', 'GC_slope_prom_hi']].agg(['mean', 'min', 'max']).T.to_string(float_format=lambda v: f'{v:+.3f}'))

def figure():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    Ws = [w for w in (1000, 2000) if (OUT / f'a2b_w{w}_curves.tsv').exists()]
    fig, axs = plt.subplots(len(Ws), 2, figsize=(10, 3.8 * len(Ws)), squeeze=False)
    col = {'distal': '#b85c00', 'prom_other': '#1f4e79', 'prom_HK': '#6a9fd4'}
    lab = {'distal': 'distal active', 'prom_other': 'promoters (other)', 'prom_HK': 'promoters (housekeeping)'}
    for r, W in enumerate(Ws):
        C = pd.read_csv(OUT / f'a2b_w{W}_curves.tsv', sep='\t'); T = pd.read_csv(OUT / f'a2b_w{W}_matched.tsv', sep='\t')
        for c_, assay in enumerate(['H3K27ac', 'ATAC']):
            ax = axs[r, c_]
            for cname in ['distal', 'prom_other', 'prom_HK']:
                q = C[(C.assay == assay) & (C.cls == cname)].groupby('bin').agg(lx=('lx_mid', 'mean'), y=('y', 'mean'),
                                                                                    lo=('y', 'min'), hi=('y', 'max'), n=('n', 'min'))
                ax.fill_between(q.lx, q.lo, q.hi, color=col[cname], alpha=0.18, lw=0)
                ax.plot(q.lx, q.y, marker='o', ms=3, color=col[cname], label=lab[cname])
            t = T[T.assay == assay]
            ax.set_title(f'{assay}, window {W} bp\ndistal − promoter: matched strength {t.matched.mean():+.2f} '
                         f'[{t.matched_lo.min():+.2f}; {t.matched_hi.max():+.2f}]; strength × GC {t.matched_strength_GC.mean():+.2f} '
                         f'[{t.matched_strength_GC_lo.min():+.2f}; {t.matched_strength_GC_hi.max():+.2f}]; unmatched {t.unmatched.mean():+.2f}',
                         fontsize=8)
            ax.set_xlabel('log mock signal (BPM per bp, other UI replicate)'); ax.set_ylabel('log2 HCMV / UI (mean per bin)')
            if r == 0 and c_ == 0: ax.legend(fontsize=7, frameon=False, loc='upper right')
    fig.suptitle('A2b. Retention at matched mock strength: distal elements vs promoters (equal-width windows; '
                 'band = range over 4 replicate pairings)', fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig(OUT / 'fig_a2b_matched_strength.png', dpi=200); print('wrote fig_a2b_matched_strength.png')

if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'figure': figure()
    else: fit_window(int(a))
