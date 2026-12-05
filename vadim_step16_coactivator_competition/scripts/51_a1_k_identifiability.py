#!/usr/bin/env python3
"""Step 16, A1b - how well is k identified, and does it really 'coincide' with the H3K27ac drop?

Model of step 11 (G1.2, step11_nonlinear/scripts/g_hyp_batch1.py), reproduced exactly:
    dRNA = X b + log2((1 + k r) / (1 + r)),   r = E / (c P)
X = intercept + TEAD1 loss (distal, promoter) + baseline covariates; E = summed HiChIP contact (or ABC sum);
P = promoter activity sqrt(H3K27ac * ATAC) + 0.05, or 1 (spec without P). Free: b, c, k.

Note: k is fitted on RNA with E = HiChIP CONTACT. No H3K27ac change enters the fit, so ChIP normalisation
(objection A) cannot bias k. A constant shift of dRNA (RNA size factors) goes into the intercept; k is set by
the contrast between low-r and high-r genes, i.e. it is already a first-order composition-robust quantity.
What has not been checked is whether k is IDENTIFIED (no CI was ever reported) and how much it depends on
the specification (step 11: 0.50 with P, 0.21 without P - the latter with the better AIC).

For every outcome x specification:
  * full fit (3 starts of c, k starts at 0.5, as in step 11);
  * profile of RSS over a k grid (b, c refitted at each k); 95% profile CI from n*log(RSS_k/RSS_min) <= 3.84;
  * gene bootstrap (B resamples, warm start from the full fit), percentile CI;
  * share of genes in the saturated regime (r > 1, r > 4): k is only seen where (1+kr)/(1+r) is near k;
  * objection B: model-implied log2((1+kr)/(1+r)) in the top decile of r vs log2 k.

Usage (repo root):  python3 .../51_a1_k_identifiability.py OUTDIR B NPROC
  e.g. quick check:  python3 vadim_step16_coactivator_competition/scripts/51_a1_k_identifiability.py vadim_step16_coactivator_competition/results 0 4
"""
import sys, time
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.optimize import least_squares

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('vadim_step16_coactivator_competition/results')
B = int(sys.argv[2]) if len(sys.argv) > 2 else 200
NP = int(sys.argv[3]) if len(sys.argv) > 3 else 4
OUT.mkdir(parents=True, exist_ok=True)
REP = OUT / 'report_a1_k_identifiability.txt'; REP.write_text('')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    with open(REP, 'a') as fh: fh.write(s + '\n')

# ------------------------------------------------------------------ data, exactly as step 11
G = pd.read_csv('vadim_step9_contact_vs_mark/results/genes_contact.tsv.gz', sep='\t')
for c in ['dT_dist', 'dT_prom', 'cls']: G[c] = G[c].fillna(0)
D = G[np.isfinite(G.dRNA) & (G.n_all >= 1)].copy()
BASE = ['logTPM', 'prom_CpG_oe', 'log_len', 'prom_ATAC', 'prom_K27', 'cls']; TE = ['dT_dist', 'dT_prom']; XC = TE + BASE
D['P'] = np.sqrt(D.prom_K27_UI_bw.clip(lower=0) * D.prom_ATAC_UI_bw.clip(lower=0)) + 0.05
D['E_cc'] = D.sum_cc; D['E_abc'] = D.A_T + D.A_N
YS = [('dRNA', 'HS68'), ('y_total_72h', 'NHDF tot72'), ('y_total_96h', 'NHDF tot96'), ('y_TT_72h', 'NHDF TT72'), ('y_TT_96h', 'NHDF TT96')]
SPECS = [('S1 contact/P', 'E_cc', 'P'), ('S2 contact, no P', 'E_cc', None), ('S3 ABC/P', 'E_abc', 'P')]
K_H3K27AC = {'2^-0.913 (distal H3K27ac, step 8)': 2 ** -0.913, '2^-0.773 (distal - promoter, step 8)': 2 ** -0.773}
GRID = np.r_[0.01, np.arange(0.025, 0.976, 0.025), 0.99]

def prep(y, E, P):
    d = D[[y, E] + XC + ([P] if P else [])].replace([np.inf, -np.inf], np.nan).dropna()
    return (d[y].to_numpy(), np.column_stack([np.ones(len(d)), d[XC].to_numpy(float)]),
            d[E].to_numpy(float), d[P].to_numpy(float) if P else np.ones(len(d)))

def resid(th, Y, X, Ev, Pv, kfix):
    p = X.shape[1]; r = Ev / (np.exp(th[p]) * Pv)
    k = kfix if kfix is not None else 1 / (1 + np.exp(-th[p + 1]))
    return X @ th[:p] + np.log2((1 + k * r) / (1 + r)) - Y

def fit(Y, X, Ev, Pv, kfix=None, th0=None):
    if th0 is not None:
        return least_squares(resid, th0, args=(Y, X, Ev, Pv, kfix), method='trf')
    best = None
    for lc0 in [np.log(np.median(Ev / Pv)) + s for s in (-2, 0, 2)]:
        th = np.r_[np.linalg.lstsq(X, Y, rcond=None)[0], lc0] if kfix is not None else \
             np.r_[np.linalg.lstsq(X, Y, rcond=None)[0], lc0, 0.0]
        r = least_squares(resid, th, args=(Y, X, Ev, Pv, kfix), method='trf')
        if best is None or r.cost < best.cost: best = r
    return best

def kof(r, p): return 1 / (1 + np.exp(-r.x[p + 1]))

def task_full(args):
    y, lab, sname, E, P = args
    Y, X, Ev, Pv = prep(y, E, P); n, p = len(Y), X.shape[1]
    f = fit(Y, X, Ev, Pv); k = kof(f, p); rss = 2 * f.cost
    prof = []
    for kk in GRID:                                        # profile: two starts (full-fit c, and fresh)
        a = fit(Y, X, Ev, Pv, kfix=kk, th0=f.x[:p + 1]); b_ = fit(Y, X, Ev, Pv, kfix=kk)
        prof.append(2 * min(a.cost, b_.cost))
    prof = np.array(prof); rmin = min(rss, prof.min())
    dev = n * np.log(prof / rmin)
    r = Ev / (np.exp(f.x[p]) * Pv)
    top = r >= np.quantile(r, 0.9)
    return dict(outcome=lab, spec=sname, n=n, aic=n * np.log(rss / n) + 2 * (p + 2), k_hat=k, c=np.exp(f.x[p]),
                frac_r_gt1=(r > 1).mean(), frac_r_gt4=(r > 4).mean(),
                tail_top_decile=np.median(np.log2((1 + k * r[top]) / (1 + r[top]))), log2_k=np.log2(k),
                _theta=f.x, _grid_dev=dev, _rss=rss)

def ci_from_profile(dev):
    ok = dev <= 3.841
    if not ok.any(): return np.nan, np.nan
    i = np.where(ok)[0]
    lo = '<%.2f' % GRID[0] if i[0] == 0 else GRID[i[0]]
    hi = '>%.2f' % GRID[-1] if i[-1] == len(GRID) - 1 else GRID[i[-1]]
    return lo, hi

def task_boot(args):
    y, E, P, theta, seed, nb = args
    Y, X, Ev, Pv = prep(y, E, P); p = X.shape[1]; rg = np.random.default_rng(seed); out = []
    for _ in range(nb):
        idx = rg.integers(0, len(Y), len(Y))
        f = fit(Y[idx], X[idx], Ev[idx], Pv[idx], th0=theta); out.append(kof(f, p))
    return out

if __name__ == '__main__':
    t0 = time.time()
    jobs = [(y, lab, s, E, P) for y, lab in YS for s, E, P in SPECS]
    with Pool(NP) as pool: full = pool.map(task_full, jobs)
    log(f'full fits + profiles: {len(full)} in {time.time() - t0:.0f} s')
    prof_rows = []
    for f in full:
        lo, hi = ci_from_profile(f['_grid_dev']); f['k_prof_lo'], f['k_prof_hi'] = lo, hi
        for kk, dv in zip(GRID, f['_grid_dev']): prof_rows.append(dict(outcome=f['outcome'], spec=f['spec'], k=kk, deviance=dv))
    if B > 0:
        spec = {s: (E, P) for s, E, P in SPECS}; ys = {lab: y for y, lab in YS}
        per = max(1, B // NP); bj = []
        for i, f in enumerate(full):
            E, P = spec[f['spec']]
            for w in range(NP): bj.append((ys[f['outcome']], E, P, f['_theta'], 1000 * i + w, per))
        with Pool(NP) as pool: bo = pool.map(task_boot, bj)
        for i, f in enumerate(full):
            ks = np.concatenate([bo[i * NP + w] for w in range(NP)])
            f['k_boot_lo'], f['k_boot_hi'] = np.percentile(ks, [2.5, 97.5]); f['B'] = len(ks)
        log(f'bootstrap done in {time.time() - t0:.0f} s')
    for f in full:
        for nm, v in K_H3K27AC.items():
            gi = np.argmin(np.abs(GRID - v)); f[f'dev_at_{nm.split()[0]}'] = f['_grid_dev'][gi]
    T = pd.DataFrame([{k: v for k, v in f.items() if not k.startswith('_')} for f in full])
    T.to_csv(OUT / 'a1_k_fits.tsv', sep='\t', index=False)
    pd.DataFrame(prof_rows).to_csv(OUT / 'a1_k_profile.tsv', sep='\t', index=False)
    pd.set_option('display.width', 250)
    log(T.to_string(index=False, float_format=lambda v: f'{v:.3f}'))
    log('\ndev_at_* = profile deviance at k = 2^-0.913 and 2^-0.773 (<= 3.84 -> inside the 95% profile CI).')
    log('tail_top_decile = model-implied log2((1+kr)/(1+r)) in the top decile of r; compare with log2_k (objection B).')

    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    Pf = pd.DataFrame(prof_rows)
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
    for ax, (s, _, _) in zip(axs, SPECS):
        for _, lab in YS:
            q = Pf[(Pf.spec == s) & (Pf.outcome == lab)]
            ax.plot(q.k, q.deviance, lw=1.6 if lab == 'HS68' else 0.9, color='k' if lab == 'HS68' else None, label=lab)
        ax.axhline(3.841, color='0.4', ls=':', lw=1)
        for nm, v in K_H3K27AC.items(): ax.axvline(v, color='#b85c00', ls='--' if '0.913' in nm else '-.', lw=1)
        ax.set_ylim(0, 40); ax.set_xlim(0, 1); ax.set_title(s, fontsize=10); ax.set_xlabel('k (output kept per unit enhancer input)')
    axs[0].set_ylabel('profile deviance  n·log(RSS_k / RSS_min)'); axs[0].legend(fontsize=7, frameon=False)
    fig.suptitle('A1b. Identifiability of k: dotted line = 95% profile threshold; orange = values implied by the H3K27ac drop '
                 '(dashed: −0.91 distal; dash-dot: −0.77 distal − promoter)', fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(OUT / 'fig_a1_k_profile.png', dpi=200)
    log(f'wrote a1_k_fits.tsv, a1_k_profile.tsv, fig_a1_k_profile.png; total {time.time() - t0:.0f} s')
