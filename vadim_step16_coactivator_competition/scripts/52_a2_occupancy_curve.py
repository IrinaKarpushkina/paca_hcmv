#!/usr/bin/env python3
"""Step 16, A2 - does baseline strength protect a distal element (competition for a limited pool)?

Competition for a pool: occupancy theta = sF/(1+sF). If the free pool falls F -> fF, retention of element i is
    r_i = theta_1/theta_0 = f (1 + u_i) / (1 + f u_i),   u_i = s_i F_0  (saturation in mock)
weak elements (u << 1) keep a fraction f, saturated ones (u >> 1) keep ~ everything. u_i is calibrated from the
mock signal x_i with ONE free scale: u_i = x_i / x50.

Outcome y_i = log2 HCMV/UI in BPM, anchored on the median of 'other' promoters of the same replicate pairing.
Without a spike-in the absolute level is not identified (README section 5), so every model has a free offset delta:
only the SHAPE of retention vs strength and differences of f between classes are tested.

Models (Gaussian, all with offset delta and controls Z = GC, CpG o/e, log width, log number of neighbours +-12.5 kb):
    M0    flat:          y = delta + Z b
    M1    competition:   y = delta + Z b + log2[f(1+u)/(1+fu)],  u = x/x50              (f, x50)
    M2    competition, f per class (unlinked / private / shared / SE), common x50          (4 f, x50)
    Mmix  background mixing (loss of ChIP enrichment): y = delta + Z b + log2[(x+ps+g)/(x+ps)]  (g)
          -> retention FALLS with strength: the opposite sign to M1
    Mspl  free cubic B-spline in log(x+ps), 6 df: ceiling for any shape of the curve
Comparison: 5-fold cross-validated Gaussian log-likelihood, folds = whole chromosomes; AIC on the full fit.

Guards against false positives
  * split replicate: x from UI replicate k, y uses the OTHER UI replicate (no regression to the mean);
  * parametric null: data simulated with UNIFORM retention (M0 true) and negative-binomial count noise calibrated
    per condition from the replicate pairs (HCMV has ~40-60 % fewer host reads). Pseudocount, depth and Jensen
    effects then act exactly as in the data. The same M0/M1 comparison on the null gives the noise-only dCVLL and f;
  * sensitivity: pseudocount 0.01 / 0.2, and elements above the 20th percentile of mock signal only.

Usage (repo root):
  python3 vadim_step16_coactivator_competition/scripts/52_a2_occupancy_curve.py features
  python3 vadim_step16_coactivator_competition/scripts/52_a2_occupancy_curve.py fit H3K27ac [NNULL=8]
  python3 vadim_step16_coactivator_competition/scripts/52_a2_occupancy_curve.py fit ATAC [NNULL=8]
  python3 vadim_step16_coactivator_competition/scripts/52_a2_occupancy_curve.py figure
"""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import least_squares, nnls
from scipy.interpolate import BSpline

R = Path('.').resolve()
OUT = R / 'vadim_step16_coactivator_competition' / 'results'
FEAT = OUT / 'a2_element_features.tsv.gz'
PS0 = 0.05
LIB = {
    'ATAC': dict(UI=['GSM8056975_ATAC_HS68_UI_rep1', 'GSM8056976_ATAC_HS68_UI_rep2'],
                 HCMV=['GSM8056977_ATAC_HS68_HCMV_rep1', 'GSM8056978_ATAC_HS68_HCMV_rep2']),
    'H3K27ac': dict(UI=['GSM8056987_H3K27ac_ChIP_HS68_UI_rep1', 'GSM8056988_H3K27ac_ChIP_HS68_UI_rep2'],
                    HCMV=['GSM8056989_H3K27ac_ChIP_HS68_HCMV_rep1', 'GSM8056990_H3K27ac_ChIP_HS68_HCMV_rep2']),
}
CHRS = [f'chr{c}' for c in list(range(1, 23)) + ['X']]
FOLD = {c: i % 5 for i, c in enumerate(CHRS)}
CLASSES = ['unlinked', 'private', 'shared', 'SE']
ZC = ['GC', 'CpG_oe', 'log_width', 'log_neigh']
PAIRS = [(k, j) for k in range(2) for j in range(2)]          # x from UI k, y = HCMV j vs UI (1-k)
rng = np.random.default_rng(1616)

def logger(path):
    path.write_text('')
    def log(*a):
        s = ' '.join(str(x) for x in a); print(s, flush=True)
        with open(path, 'a') as fh: fh.write(s + '\n')
    return log

# =================================================================== features
def features():
    import twobitreader
    el = pd.read_csv(OUT / 'a1_distal_per_rep.tsv.gz', sep='\t', usecols=['element_id', 'chr', 'start', 'end'])
    tb = twobitreader.TwoBitFile(str(R / '_data_local/bw/hg19.2bit'))
    gc, cpg = [], []
    for c, s, e in zip(el.chr, el.start, el.end):
        q = tb[c][int(s):int(e)].upper(); n = max(1, len(q) - q.count('N'))
        g, cc = q.count('G'), q.count('C')
        gc.append((g + cc) / n); cpg.append(q.count('CG') * n / max(1, g * cc))
    el['GC'] = gc; el['CpG_oe'] = cpg; el['log_width'] = np.log(el.end - el.start)
    nb = np.zeros(len(el), int); mid = ((el.start + el.end) // 2).to_numpy()
    for c, idx in el.groupby('chr').indices.items():
        o = np.argsort(mid[idx]); m = mid[idx][o]
        nb[idx[o]] = np.searchsorted(m, m + 12500, side='right') - np.searchsorted(m, m - 12500) - 1
    el['log_neigh'] = np.log1p(nb)
    # classes exactly as step 10 (31_alternatives.py, sections 4-5)
    L = pd.read_csv(R / 'vadim_step1_distal_landscape/results/element_gene_links.tsv.gz', sep='\t')
    L = L[L.link == 'HiChIP'].copy()
    E = L.drop_duplicates('element_id')[['element_id', 'chr', 'start', 'end', 'activity']].sort_values(['chr', 'start']).reset_index(drop=True)
    cid = np.empty(len(E), int); k = -1; pc, pe = None, -1e18
    for i, (c, s, e) in enumerate(zip(E.chr, E.start, E.end)):
        if c != pc or s - pe > 12500: k += 1; pe = e
        else: pe = max(pe, e)
        pc = c; cid[i] = k
    E['cluster'] = cid
    C = E.groupby('cluster').agg(sig=('activity', 'sum'), n_el=('activity', 'size')).sort_values('sig').reset_index()
    xx = np.arange(len(C)) / (len(C) - 1); yy = C.sig.to_numpy() / C.sig.max()
    C['SE'] = C.sig > C.sig.iloc[int(np.argmin(yy - xx))]
    E = E.merge(C[['cluster', 'SE']], on='cluster')
    ng = L.groupby('element_id').gene_id.nunique()
    el['n_genes'] = el.element_id.map(ng).fillna(0).astype(int)
    el['SE'] = el.element_id.map(E.set_index('element_id').SE).fillna(False).astype(bool)
    el['cls'] = np.select([el.SE, el.n_genes > 1, el.n_genes == 1], ['SE', 'shared', 'private'], 'unlinked')
    el.drop(columns=['chr', 'start', 'end']).to_csv(FEAT, sep='\t', index=False)
    print(el.cls.value_counts().to_string(), f'\nSE clusters: {int(C.SE.sum())}; wrote {FEAT.name}')

# =================================================================== models
def bspline(lx, lo, hi, knots_int):
    t = np.r_[[lo] * 4, knots_int, [hi] * 4]
    return BSpline.design_matrix(np.clip(lx, lo, hi), t, 3).toarray()

class Fitter:
    """fits one model on rows `tr`, predicts rows `te`."""
    def __init__(self, y, x, Z, g, ps):
        self.y, self.x, self.g, self.ps = y, x, g, ps
        self.X = np.column_stack([np.ones(len(y)), Z]); self.lx = np.log(x + ps)

    def term(self, model, e, x, g):
        if model == 'M1':
            f = np.exp(e[0]); u = x / np.exp(e[1]); return np.log2(f * (1 + u) / (1 + f * u))
        if model == 'M1c':                                     # the hypothesis proper: pool shrinks, f in (0, 1)
            f = 1 / (1 + np.exp(-e[0])); u = x / np.exp(e[1]); return np.log2(f * (1 + u) / (1 + f * u))
        if model == 'M2':
            f = np.exp(e[:4])[g]; u = x / np.exp(e[4]); return np.log2(f * (1 + u) / (1 + f * u))
        if model == 'Mmix':
            return np.log2((x + self.ps + np.exp(e[0])) / (x + self.ps))
        return 0.0

    def starts(self, model, tr, warm):
        if warm is not None: return [warm]
        lm = np.log(np.median(self.x[tr]) + 1e-9)
        if model == 'M1': return [np.array([np.log(f0), lm + d]) for f0 in (0.3, 0.7, 3.0) for d in (-2, 0, 2)]
        if model == 'M1c': return [np.array([np.log(f0 / (1 - f0)), lm + d]) for f0 in (0.3, 0.7, 0.95) for d in (-2, 0, 2)]
        if model == 'Mmix': return [np.array([lm + d]) for d in (-3, -1, 1)]
        raise ValueError

    def fit(self, model, tr, te=None, warm=None):
        y, X, x, g = self.y[tr], self.X[tr], self.x[tr], self.g[tr]
        if model == 'M0':
            b = np.linalg.lstsq(X, y, rcond=None)[0]; th = b; pred = lambda Xn, xn, gn, lxn: Xn @ b
            npar = X.shape[1]; jac = None
        elif model == 'Mspl':
            lo, hi = self.lx[tr].min(), self.lx[tr].max(); kn = np.quantile(self.lx[tr], [0.25, 0.5, 0.75])
            Bm = lambda lxn: bspline(lxn, lo, hi, kn)
            A = np.column_stack([X[:, 1:], Bm(self.lx[tr])]); b = np.linalg.lstsq(A, y, rcond=None)[0]; th = b
            pred = lambda Xn, xn, gn, lxn: np.column_stack([Xn[:, 1:], Bm(lxn)]) @ b
            npar = A.shape[1]; jac = None
        else:
            p = X.shape[1]
            def res(t): return X @ t[:p] + self.term(model, t[p:], x, g) - y
            best = None
            for e0 in self.starts(model, tr, warm):
                b0 = np.linalg.lstsq(X, y - self.term(model, e0, x, g), rcond=None)[0]
                r = least_squares(res, np.r_[b0, e0], method='trf', x_scale='jac')
                if best is None or r.cost < best.cost: best = r
            th = best.x; jac = best.jac; npar = len(th)
            pred = lambda Xn, xn, gn, lxn: Xn @ th[:p] + self.term(model, th[p:], xn, gn)
        rss = float(((pred(X, x, g, self.lx[tr]) - y) ** 2).sum())
        out = dict(th=th, rss=rss, n=int(tr.sum()), npar=npar, jac=jac)
        if te is not None:
            out['pred_te'] = pred(self.X[te], self.x[te], self.g[te], self.lx[te])
        return out

def cv_ll(F, model, fold, ok, warm=None):
    ll = np.full(len(F.y), np.nan)
    for f in range(5):
        tr = ok & (fold != f); te = ok & (fold == f)
        o = F.fit(model, tr, te, warm=warm); s2 = o['rss'] / o['n']
        ll[te] = -0.5 * np.log(2 * np.pi * s2) - (F.y[te] - o['pred_te']) ** 2 / (2 * s2)
    return ll

def param_table(model, o, p):
    """extra parameters with Gauss-Newton SE (log scale)."""
    if model not in ('M1', 'M1c', 'M2', 'Mmix'): return {}
    e = o['th'][p:]; s2 = o['rss'] / (o['n'] - o['npar'])
    try: se = np.sqrt(np.diag(s2 * np.linalg.pinv(o['jac'].T @ o['jac'])))[p:]
    except Exception: se = np.full(len(e), np.nan)
    names = {'M1': ['f', 'x50'], 'M1c': ['fc', 'x50c'], 'M2': [f'f_{c}' for c in CLASSES] + ['x50'], 'Mmix': ['g']}[model]
    d = {}
    for i, (nm, v, s) in enumerate(zip(names, e, se)):
        tf = (lambda z: 1 / (1 + np.exp(-z))) if (model == 'M1c' and i == 0) else np.exp
        d[nm] = tf(v); d[nm + '_lo'] = tf(v - 1.96 * s); d[nm + '_hi'] = tf(v + 1.96 * s)
    return d

# =================================================================== null: uniform retention + count noise
def noise_params(S1, S2):
    ok = (S1 > 0) & (S2 > 0); sc = np.median(S1[ok] / S2[ok]); S2s = S2 * sc
    m = (S1 + S2s) / 2; v = (S1 - S2s) ** 2 / 2
    b = pd.qcut(m, 50, duplicates='drop')
    A = pd.DataFrame(dict(m=m, v=v)).groupby(b, observed=True).mean()
    (kappa, phi), _ = nnls(np.column_stack([A.m, A.m ** 2]), A.v.to_numpy())
    return max(kappa, 1e-9), phi, sc

def nb_draw(mean_S, kappa, phi):
    mu = np.maximum(mean_S / kappa, 1e-9)
    if phi < 1e-6: return kappa * rng.poisson(mu)
    r = 1 / phi; return kappa * rng.negative_binomial(r, r / (r + mu))

# =================================================================== fit one assay
def fit_assay(assay, nnull):
    t0 = time.time(); log = logger(OUT / f'report_a2_{assay}.txt')
    el = pd.read_csv(OUT / 'a1_distal_per_rep.tsv.gz', sep='\t').merge(pd.read_csv(FEAT, sep='\t'), on='element_id')
    reg = pd.read_csv(OUT / 'a1_region_signal_per_rep.tsv.gz', sep='\t'); pr = reg[reg.cls == 'prom_other']
    U, H = LIB[assay]['UI'], LIB[assay]['HCMV']
    Z = el[ZC].to_numpy(float); Z = (Z - Z.mean(0)) / Z.std(0)
    fold = el.chr.map(FOLD).to_numpy(); g = el.cls.map({c: i for i, c in enumerate(CLASSES)}).to_numpy()
    Lw = (el.end - el.start).to_numpy(float); n = len(el); allr = np.ones(n, bool)
    log(f'A2 {assay}: {n} active distal elements; classes ' + ', '.join(f'{c} {int((g == i).sum())}' for i, c in enumerate(CLASSES)))
    rel = np.corrcoef(np.log(el[U[0]] + PS0), np.log(el[U[1]] + PS0))[0, 1]
    log(f'reliability of log mock signal between UI replicates: r = {rel:.3f} (noise in x attenuates M1 toward M0: conservative)')

    def pairing_data(k, j, ps):
        x = el[U[k]].to_numpy(); y = np.log2((el[H[j]] + ps) / (el[U[1 - k]] + ps)).to_numpy()
        sel = pr[U[k]] >= pr[U[k]].median()
        anc = np.median(np.log2((pr.loc[sel, H[j]] + ps) / (pr.loc[sel, U[1 - k]] + ps)))
        return x, y - anc, anc

    rows, curves = [], []
    for (k, j) in PAIRS:
        x, y, anc = pairing_data(k, j, PS0); F = Fitter(y, x, Z, g, PS0); p = F.X.shape[1]
        full = {m: F.fit(m, allr) for m in ['M0', 'M1', 'M1c', 'Mmix', 'Mspl']}
        e1 = full['M1']['th'][p:]
        full['M2'] = F.fit('M2', allr, warm=np.r_[[e1[0]] * 4, e1[1]])
        ll = {'M0': cv_ll(F, 'M0', fold, allr), 'Mspl': cv_ll(F, 'Mspl', fold, allr),
              'M1': cv_ll(F, 'M1', fold, allr, warm=e1), 'M1c': cv_ll(F, 'M1c', fold, allr, warm=full['M1c']['th'][p:]),
              'Mmix': cv_ll(F, 'Mmix', fold, allr, warm=full['Mmix']['th'][p:]),
              'M2': cv_ll(F, 'M2', fold, allr, warm=full['M2']['th'][p:])}
        for m in ['M0', 'M1', 'M1c', 'M2', 'Mmix', 'Mspl']:
            o = full[m]; d = ll[m] - ll['M0']; dm = ll[m] - ll['M1']
            rows.append(dict(assay=assay, pairing=f'UI{k+1}->HCMV{j+1}', model=m, n=n, npar=o['npar'],
                             aic=n * np.log(o['rss'] / n) + 2 * (o['npar'] + 1), cvll=ll[m].sum(),
                             d_cvll_vs_M0=d.sum(), d_cvll_vs_M0_se=d.std() * np.sqrt(n),
                             d_cvll_vs_M1=dm.sum(), d_cvll_vs_M1_se=dm.std() * np.sqrt(n), anchor=anc, **param_table(m, o, p)))
        # binned curve (centred): mean y by decile of log x, and model means
        dec = pd.qcut(np.log(x + PS0), 10, labels=False)
        for m in ['data', 'M0', 'M1', 'M1c', 'Mmix']:
            v = y if m == 'data' else (F.X @ full[m]['th'][:p] + F.term(m, full[m]['th'][p:], x, g) if m != 'M0' else F.X @ full['M0']['th'])
            mb = pd.Series(v).groupby(dec).mean().to_numpy(); mb = mb - v.mean()
            for di in range(10):
                curves.append(dict(pairing=f'{k}{j}', series=m, decile=di + 1, x_mid=np.median(x[dec == di]), value=mb[di]))
        boot = []
        for _ in range(200):
            ib = rng.integers(0, n, n); s = pd.Series(y[ib]).groupby(dec[ib]).mean().to_numpy(); boot.append(s - y[ib].mean())
        lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)
        for di in range(10): curves.append(dict(pairing=f'{k}{j}', series='data_lo', decile=di + 1, x_mid=np.nan, value=lo[di]))
        for di in range(10): curves.append(dict(pairing=f'{k}{j}', series='data_hi', decile=di + 1, x_mid=np.nan, value=hi[di]))
        log(f'  pairing UI{k+1}->HCMV{j+1} done ({time.time() - t0:.0f} s)')
    T = pd.DataFrame(rows); T.to_csv(OUT / f'a2_{assay}_models.tsv', sep='\t', index=False)

    # ---------------------------------------------------------------- sensitivity (M0 vs M1)
    sens = []
    for lab, ps, sub in [('pseudocount 0.01', 0.01, None), ('pseudocount 0.2', 0.2, None), ('mock signal > 20th pct', PS0, 0.2)]:
        for (k, j) in PAIRS:
            x, y, _ = pairing_data(k, j, ps); ok = allr if sub is None else (x > np.quantile(x, sub))
            F = Fitter(y, x, Z, g, ps); p = F.X.shape[1]; o1 = F.fit('M1', ok)
            d = cv_ll(F, 'M1', fold, ok, warm=o1['th'][p:]) - cv_ll(F, 'M0', fold, ok)
            pt = param_table('M1', o1, p)
            sens.append(dict(assay=assay, check=lab, pairing=f'UI{k+1}->HCMV{j+1}', n=int(ok.sum()),
                             d_cvll=np.nansum(d), d_cvll_se=np.nanstd(d) * np.sqrt(ok.sum()), f=pt['f'], f_lo=pt['f_lo'], f_hi=pt['f_hi'], x50=pt['x50']))
    Sn = pd.DataFrame(sens); Sn.to_csv(OUT / f'a2_{assay}_sensitivity.tsv', sep='\t', index=False)

    # ---------------------------------------------------------------- parametric null
    SU = [el[u].to_numpy() * Lw for u in U]; SH = [el[h].to_numpy() * Lw for h in H]
    kU, phU, scU = noise_params(*SU); kH, phH, scH = noise_params(*SH)
    muU = (SU[0] + SU[1] * scU) / 2; muH = (SH[0] + SH[1] * scH) / 2
    ok = muU > 0; c = np.median(muH[ok] / muU[ok])
    log(f'noise (BPM*bp units): UI kappa {kU:.3g} phi {phU:.3g}; HCMV kappa {kH:.3g} phi {phH:.3g}; '
        f'HCMV/UI kappa ratio {kH / kU:.2f} (~ inverse effective depth ratio); global retention c = {c:.3f}')
    nul, ncurve = [], []
    for s in range(nnull):
        k, j = PAIRS[s % 4]
        xs = nb_draw(muU, kU, phU) / Lw; uo = nb_draw(muU, kU, phU) / Lw; hs = nb_draw(c * muU, kH, phH) / Lw
        y = np.log2((hs + PS0) / (uo + PS0)); F = Fitter(y, xs, Z, g, PS0); p = F.X.shape[1]
        l0 = cv_ll(F, 'M0', fold, allr)
        o1 = F.fit('M1', allr); d = cv_ll(F, 'M1', fold, allr, warm=o1['th'][p:]) - l0
        oc = F.fit('M1c', allr); dc = cv_ll(F, 'M1c', fold, allr, warm=oc['th'][p:]) - l0
        om = F.fit('Mmix', allr); dm = cv_ll(F, 'Mmix', fold, allr, warm=om['th'][p:]) - l0
        pt = param_table('M1', o1, p); pc = param_table('M1c', oc, p)
        nul.append(dict(sim=s, d_cvll_M1=d.sum(), d_cvll_M1c=dc.sum(), d_cvll_Mmix=dm.sum(), f=pt['f'], x50=pt['x50'], fc=pc['fc']))
        dec = pd.qcut(np.log(xs + PS0), 10, labels=False); mb = pd.Series(y).groupby(dec).mean().to_numpy() - y.mean()
        for di in range(10): ncurve.append(dict(sim=s, decile=di + 1, value=mb[di]))
    N = pd.DataFrame(nul); N.to_csv(OUT / f'a2_{assay}_null.tsv', sep='\t', index=False)
    C = pd.DataFrame(curves)
    if len(ncurve):
        nc = pd.DataFrame(ncurve).groupby('decile').value.agg(['mean', 'min', 'max']).reset_index()
        for _, r in nc.iterrows():
            for ser, v in [('nullsim', r['mean']), ('nullsim_lo', r['min']), ('nullsim_hi', r['max'])]:
                C.loc[len(C)] = dict(pairing='all', series=ser, decile=int(r.decile), x_mid=np.nan, value=v)
    C.to_csv(OUT / f'a2_{assay}_binned.tsv', sep='\t', index=False)

    # ---------------------------------------------------------------- report
    pd.set_option('display.width', 250)
    cols = ['pairing', 'model', 'npar', 'aic', 'd_cvll_vs_M0', 'd_cvll_vs_M0_se', 'd_cvll_vs_M1', 'd_cvll_vs_M1_se']
    log('\nModels (cross-validated log-likelihood, folds = chromosomes; SE from element-level paired differences):')
    log(T[cols].to_string(index=False, float_format=lambda v: f'{v:.1f}'))
    pcols = [c for c in T.columns if c.startswith(('f', 'x50', 'g')) and c not in ('fold',)]
    log('\nParameters (95% CI, Gauss-Newton on log scale):')
    log(T[T.model.isin(['M1', 'M1c', 'M2', 'Mmix'])][['pairing', 'model'] + pcols].dropna(axis=1, how='all').to_string(index=False, float_format=lambda v: f'{v:.3g}'))
    log('\nSensitivity, M1 vs M0:'); log(Sn.to_string(index=False, float_format=lambda v: f'{v:.3g}'))
    if len(N):
        log(f'\nNull (uniform retention + calibrated count noise), {len(N)} simulations:')
        log(N.describe().loc[['mean', 'min', 'max']].to_string(float_format=lambda v: f'{v:.3g}'))
    m1 = T[T.model == 'M1']; m1c = T[T.model == 'M1c']; m2 = T[T.model == 'M2']; mx = T[T.model == 'Mmix']
    nmax = N.d_cvll_M1.max() if len(N) else np.nan
    log('\nVerdict inputs:')
    log(f'  M1 (free f) vs M0 dCVLL per pairing: {", ".join(f"{v:.1f}" for v in m1.d_cvll_vs_M0)}; null range '
        + (f'{N.d_cvll_M1.min():.1f}..{nmax:.1f}' if len(N) else 'n/a'))
    log(f'  M1 f per pairing: {", ".join(f"{v:.3f}" for v in m1.f)}  (f > 1: retention FALLS with strength)'
        + (f'; null f {N.f.min():.3f}..{N.f.max():.3f}' if len(N) else ''))
    log(f'  M1c (f<1, hypothesis) vs M0 dCVLL per pairing: {", ".join(f"{v:.1f}" for v in m1c.d_cvll_vs_M0)}; fc '
        f'{", ".join(f"{v:.3f}" for v in m1c.fc)}' + (f'; null {N.d_cvll_M1c.min():.1f}..{N.d_cvll_M1c.max():.1f}' if len(N) else ''))
    log(f'  M2 vs M1 dCVLL per pairing: {", ".join(f"{v:.1f}" for v in m2.d_cvll_vs_M1)}')
    log(f'  Mmix vs M0 dCVLL per pairing: {", ".join(f"{v:.1f}" for v in mx.d_cvll_vs_M0)}')
    log(f'done in {time.time() - t0:.0f} s')

# =================================================================== figure
def figure():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    assays = [a for a in ['H3K27ac', 'ATAC'] if (OUT / f'a2_{a}_models.tsv').exists()]
    fig, axs = plt.subplots(len(assays), 3, figsize=(13, 3.9 * len(assays)), squeeze=False)
    col = {'data': 'k', 'M0': '0.5', 'M1': '#b85c00', 'M1c': '#d9a400', 'Mmix': '#1f4e79'}
    for r, a in enumerate(assays):
        C = pd.read_csv(OUT / f'a2_{a}_binned.tsv', sep='\t'); T = pd.read_csv(OUT / f'a2_{a}_models.tsv', sep='\t')
        ax = axs[r, 0]; P = C[C.pairing != 'all']
        avg = P.groupby(['series', 'decile']).value.mean().unstack(0)
        ax.fill_between(avg.index, avg.data_lo, avg.data_hi, color='0.85', label='data, 95% CI')
        nl = C[C.pairing == 'all']
        if len(nl):
            nn = nl.pivot(index='decile', columns='series', values='value')
            ax.fill_between(nn.index, nn.nullsim_lo, nn.nullsim_hi, color='#cde3c5', alpha=0.8)
            ax.plot(nn.index, nn.nullsim, color='#3a7d2c', lw=1.2, ls=':', label='null: uniform retention + count noise')
        for s, lab in [('data', 'data (split replicate)'), ('M0', 'M0 flat'), ('M1c', 'M1c competition, f < 1'),
                       ('M1', 'M1 saturating, f free'), ('Mmix', 'Mmix background mixing')]:
            ax.plot(avg.index, avg[s], color=col[s], marker='o' if s == 'data' else None, ms=3, lw=1.6 if s == 'data' else 1.2, label=lab)
        ax.set_xlabel('decile of mock signal (x from the other UI replicate)'); ax.set_ylabel('log2 retention, centred')
        ax.set_title(f'{a}: retention vs baseline strength', fontsize=10)
        if r == 0: ax.legend(fontsize=7, frameon=False)
        ax = axs[r, 1]; models = ['M1c', 'M1', 'M2', 'Mmix', 'Mspl']
        for i, m in enumerate(models):
            q = T[T.model == m]
            ax.errorbar(np.full(len(q), i) + np.linspace(-0.15, 0.15, len(q)), q.d_cvll_vs_M0, yerr=1.96 * q.d_cvll_vs_M0_se, fmt='o', ms=4, capsize=2,
                        color=col.get(m, '0.3'))
        Nf = OUT / f'a2_{a}_null.tsv'
        if Nf.exists() and len(pd.read_csv(Nf, sep='\t')):
            N = pd.read_csv(Nf, sep='\t'); ax.axhspan(N.d_cvll_M1.min(), N.d_cvll_M1.max(), color='#cde3c5', label='M1 on null data')
            ax.legend(fontsize=7, frameon=False)
        ax.axhline(0, color='k', lw=0.8); ax.set_xticks(range(len(models))); ax.set_xticklabels(models)
        ax.set_ylabel('ΔCV log-likelihood vs M0'); ax.set_title('cross-validated fit (4 replicate pairings)', fontsize=10)
        ax = axs[r, 2]; q = T[T.model == 'M2']
        for i, c in enumerate(CLASSES):
            ax.errorbar(np.full(len(q), i) + np.linspace(-0.15, 0.15, len(q)), q[f'f_{c}'],
                        yerr=[q[f'f_{c}'] - q[f'f_{c}_lo'], q[f'f_{c}_hi'] - q[f'f_{c}']], fmt='o', ms=4, capsize=2, color='#b85c00')
        m1 = T[T.model == 'M1']; ax.axhspan(m1.f_lo.min(), m1.f_hi.max(), color='0.88', label='M1 common f')
        ax.set_xticks(range(4)); ax.set_xticklabels(CLASSES); ax.set_ylabel('f (pool retained, M2)'); ax.set_yscale('log')
        ax.set_title('M2: f per element class, common x50', fontsize=10); ax.legend(fontsize=7, frameon=False)
    fig.suptitle('A2. Does baseline strength protect distal elements? Competition with a shrinking pool (M1c, f < 1) vs flat (M0), free saturating (M1) and background mixing (Mmix)', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(OUT / 'fig_a2_occupancy_curve.png', dpi=200)
    print('wrote fig_a2_occupancy_curve.png')

if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'features': features()
    elif cmd == 'fit': fit_assay(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 8)
    elif cmd == 'figure': figure()
