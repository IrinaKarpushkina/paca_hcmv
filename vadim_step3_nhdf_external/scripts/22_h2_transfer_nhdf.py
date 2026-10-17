#!/usr/bin/env python3
"""Step 22 — transfer of the HS68 regulatory gene groups (H1/H2) to NHDF.

Question: is the H1 effect (genes with a small TEAD1 input and a large non-TEAD1
landscape fall MORE at equal TEAD1 loss) visible in an independent fibroblast
model, and does it sit in newly made RNA (TT-seq) or only in total RNA?

Groups are fixed in HS68 (step 2, gene_groups_for_H2.tsv.gz, 3 Oct 2026) before
looking at NHDF; chromatin features are HS68 features (external, not re-measured).

Contrasts
  A (main, pre-specified H1.3/H1.9): small TEAD1 tercile, alt = high (259, smallTEAD1_manyAlt)
    vs alt = none (TEAD1 only, 872).
  B (original H2 wording): smallTEAD1_manyAlt vs all TEAD1_only (1 665).
  C positive control: cls = 1 (EMT / adhesion / NF-kB class) vs cls = 0.

Outcomes
  HS68 48 h dRNA (supp11 shrunk LFC, as in step 2);
  NHDF DESeq2 apeglm LFC: total 72/96 h, TT 72/96 h (step 21);
  NHDF limma interaction D = LFC_TT − LFC_total, 72/96 h (step 21).

Statistics: medians + Mann–Whitney; OLS  y ~ manyAlt + dT_dist + dT_prom [+ cls]
(equal TEAD1 loss) with HC3 SE; gene bootstrap (2 000) resampling genes jointly
across outcomes, so differences between outcomes (96 − 72 h, TT − total) get CIs.
Main estimates use the genes measured in all NHDF outcomes (common set).
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu

P = Path(os.environ.get('PROJ', '/l/users/vadim.gvozdev/molecularka_reproduction_20260922'))
OUT = P / 'step22_h2_nhdf'
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261018)
LOG = []
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ------------------------------------------------------------------ inputs
g = pd.read_csv(P / 'step2_model' / 'gene_groups_for_H2.tsv.gz', sep='\t')
g['key'] = g.gene_id.str.replace(r'\.\d+$', '', regex=True)
g = g.drop_duplicates('key').set_index('key')
log(f'HS68 groups: {len(g)} genes; group_H2 {g.group_H2.value_counts().to_dict()}; cls=1: {int(g.cls.sum())}')

D21 = P / 'step21_nhdf_de'
Y = pd.DataFrame(index=g.index)
Y['HS68_48h'] = g.dRNA
for fr in ('total', 'TT'):
    for t in (72, 96):
        d = pd.read_csv(D21 / f'deseq2_{fr}_{t}h.tsv.gz', sep='\t').drop_duplicates('key').set_index('key')
        Y[f'{fr}_{t}h'] = d.lfc_shrunk.reindex(Y.index)
for t in (72, 96):
    d = pd.read_csv(D21 / f'limma_fraction_x_infection_{t}h.tsv.gz', sep='\t').drop_duplicates('key').set_index('key')
    Y[f'D_{t}h'] = d.D_TT_minus_total.reindex(Y.index)
NH = [c for c in Y.columns if c != 'HS68_48h']
OUTC = ['HS68_48h'] + NH
common = Y[NH].notna().all(axis=1)
log('coverage in NHDF (non-missing): ' + ', '.join(f'{c}={Y[c].notna().sum()}' for c in NH)
    + f'; common set {common.sum()}')

G = g[['T', 'alt', 'group_H2', 'cls', 'dT_dist', 'dT_prom', 'lA_T', 'lA_N']].join(Y)
G['manyAlt'] = (G.group_H2 == 'smallTEAD1_manyAlt').astype(int)
for grp, sub in G.groupby('group_H2'):
    log(f'  {grp:20s} n={len(sub):5d}  in common set {int(common[sub.index].sum())}')

subA = G[(G['T'] == 'small') & G.alt.isin(['high', 'none'])]
subB = G[G.group_H2.isin(['smallTEAD1_manyAlt', 'TEAD1_only'])]

# ------------------------------------------------------------------ helpers
FORM1 = '{y} ~ manyAlt + dT_dist + dT_prom'
FORM2 = '{y} ~ manyAlt + dT_dist + dT_prom + cls'

def ols_coef(df, y, form):
    d = df[[y, 'manyAlt', 'dT_dist', 'dT_prom', 'cls']].dropna()
    m = smf.ols(form.format(y=y), data=d).fit(cov_type='HC3')
    lo, hi = m.conf_int().loc['manyAlt']
    return m.params['manyAlt'], lo, hi, m.pvalues['manyAlt'], len(d)

def summarise(df, label, restrict_common):
    rows = []
    d0 = df[common.reindex(df.index).values] if restrict_common else df
    for y in OUTC:
        d = d0[[y, 'manyAlt']].dropna()
        a, b = d.loc[d.manyAlt == 1, y], d.loc[d.manyAlt == 0, y]
        mw = mannwhitneyu(a, b).pvalue
        c1 = ols_coef(d0, y, FORM1); c2 = ols_coef(d0, y, FORM2)
        rows.append(dict(contrast=label, set='common' if restrict_common else 'all', outcome=y,
                         n_manyAlt=len(a), n_ref=len(b), med_manyAlt=a.median(), med_ref=b.median(),
                         med_diff=a.median() - b.median(), mw_p=mw,
                         beta_M1=c1[0], M1_lo=c1[1], M1_hi=c1[2], M1_p=c1[3],
                         beta_M2=c2[0], M2_lo=c2[1], M2_hi=c2[2], M2_p=c2[3]))
    return pd.DataFrame(rows)

res = pd.concat([summarise(subA, 'A: small tercile, manyAlt vs TEAD1-only', True),
                 summarise(subA, 'A: small tercile, manyAlt vs TEAD1-only', False),
                 summarise(subB, 'B: manyAlt vs all TEAD1-only', True)], ignore_index=True)
res.to_csv(OUT / 'h2_transfer_estimates.tsv', sep='\t', index=False)
fmt = lambda r: f"{r.beta_M2:+.3f} [{r.M2_lo:+.3f}; {r.M2_hi:+.3f}] p={r.M2_p:.1e}"
for (lab, st), sub in res.groupby(['contrast', 'set'], sort=False):
    log(f'\n{lab} — {st} genes')
    log(f'  {"outcome":10s} {"n":>9s} {"median manyAlt/ref":>20s} {"diff":>7s} {"MW p":>8s}   M1 (=TEAD1 loss)                 M2 (+cls)')
    for r in sub.itertuples():
        log(f'  {r.outcome:10s} {r.n_manyAlt:4d}/{r.n_ref:<4d} {r.med_manyAlt:+9.3f}/{r.med_ref:+.3f} {r.med_diff:+7.3f} {r.mw_p:8.1e}   '
            f'{r.beta_M1:+.3f} [{r.M1_lo:+.3f}; {r.M1_hi:+.3f}] p={r.M1_p:.1e}   {fmt(r)}')

# ------------------------------------------------------------------ joint gene bootstrap (contrast A, common set, M2)
dA = subA[common.reindex(subA.index).values].dropna(subset=['dT_dist', 'dT_prom', 'cls'])
X = np.column_stack([np.ones(len(dA)), dA.manyAlt, dA.dT_dist, dA.dT_prom, dA.cls])
Yb = dA[OUTC].values
def betas(idx):
    b, *_ = np.linalg.lstsq(X[idx], Yb[idx], rcond=None)
    return b[1]
B = 2000
boot = np.array([betas(rng.integers(0, len(dA), len(dA))) for _ in range(B)])
point = betas(np.arange(len(dA)))
bt = pd.DataFrame(boot, columns=OUTC)
diffs = {'total_96h − total_72h': ('total_96h', 'total_72h'), 'TT_96h − TT_72h': ('TT_96h', 'TT_72h'),
         'TT_96h − total_96h': ('TT_96h', 'total_96h'), 'TT_72h − total_72h': ('TT_72h', 'total_72h')}
brows = [dict(quantity=c, estimate=point[i], lo=np.percentile(boot[:, i], 2.5), hi=np.percentile(boot[:, i], 97.5),
              p_boot=2 * min((boot[:, i] > 0).mean(), (boot[:, i] < 0).mean()))
         for i, c in enumerate(OUTC)]
for nm, (a, b) in diffs.items():
    v = bt[a] - bt[b]; e = point[OUTC.index(a)] - point[OUTC.index(b)]
    brows.append(dict(quantity=nm, estimate=e, lo=v.quantile(.025), hi=v.quantile(.975),
                      p_boot=2 * min((v > 0).mean(), (v < 0).mean())))
BT = pd.DataFrame(brows)
BT.to_csv(OUT / 'h2_transfer_bootstrap_M2.tsv', sep='\t', index=False)
log(f'\nJoint gene bootstrap, contrast A, common set (n={len(dA)}: {int(dA.manyAlt.sum())} manyAlt / {int((1-dA.manyAlt).sum())} TEAD1-only), M2 coefficient of manyAlt:')
for r in BT.itertuples():
    log(f'  {r.quantity:24s} {r.estimate:+.3f} [{r.lo:+.3f}; {r.hi:+.3f}]  p_boot={max(r.p_boot, 1/B):.3g}')

# ------------------------------------------------------------------ small-tercile strata + positive control
st = G[G['T'] == 'small'].groupby('alt')[OUTC].median().reindex(['none', 'low', 'high'])
st.insert(0, 'n', G[G['T'] == 'small'].groupby('alt').size().reindex(st.index))
st.to_csv(OUT / 'small_tercile_medians_by_alt.tsv', sep='\t')
log('\nSmall TEAD1 tercile: median LFC by size of non-TEAD1 landscape (all genes per column):')
log(st.round(3).to_string())

pc = []
for y in OUTC:
    a, b = G.loc[G.cls == 1, y].dropna(), G.loc[G.cls == 0, y].dropna()
    pc.append(dict(outcome=y, n_cls=len(a), med_cls=a.median(), med_rest=b.median(),
                   diff=a.median() - b.median(), mw_p=mannwhitneyu(a, b).pvalue))
PC = pd.DataFrame(pc); PC.to_csv(OUT / 'positive_control_cls.tsv', sep='\t', index=False)
log('\nPositive control (cls = 1 vs 0, all 6 264 genes):')
log(PC.round({'med_cls': 3, 'med_rest': 3, 'diff': 3}).to_string(index=False))

# ------------------------------------------------------------------ figures
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
lab = {'HS68_48h': 'HS68 48 h\n(original)', 'total_72h': 'NHDF total\n72 h', 'total_96h': 'NHDF total\n96 h',
       'TT_72h': 'NHDF TT\n72 h', 'TT_96h': 'NHDF TT\n96 h', 'D_72h': 'TT − total\n72 h', 'D_96h': 'TT − total\n96 h'}
fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.4), gridspec_kw={'width_ratios': [1.25, 1]})
ax = axes[0]
r = BT.set_index('quantity').loc[OUTC]
cols = ['#555555', '#4C78A8', '#4C78A8', '#E45756', '#E45756', '#9467BD', '#9467BD']
for i, (q, row) in enumerate(r.iterrows()):
    ax.errorbar(i, row.estimate, yerr=[[row.estimate - row.lo], [row.hi - row.estimate]], fmt='o',
                color=cols[i], capsize=4, ms=7, mfc='white' if q.endswith('72h') else cols[i])
ax.axhline(0, color='k', lw=.6)
ax.axvline(0.5, color='grey', lw=.5, ls=':'); ax.axvline(4.5, color='grey', lw=.5, ls=':')
ax.set_xticks(range(len(OUTC))); ax.set_xticklabels([lab[c] for c in OUTC], fontsize=8)
ax.set_ylabel('effect of large non-TEAD1 landscape\n(log2FC, at equal TEAD1 loss)')
ax.set_title(f'Small TEAD1 tercile: {int(dA.manyAlt.sum())} manyAlt vs {int((1-dA.manyAlt).sum())} TEAD1-only genes\n'
             'OLS + dT_dist + dT_prom + class, 95% gene-bootstrap CI (open = 72 h, filled = 96 h)', fontsize=9)
ax = axes[1]
small = G[G['T'] == 'small']
pos = 0; ticks = []; tl = []
for j, y in enumerate(['HS68_48h', 'total_96h', 'TT_96h']):
    for k, (a, colr) in enumerate(zip(['none', 'low', 'high'], ['#BBBBBB', '#8DA0CB', '#C0392B'])):
        v = small.loc[small.alt == a, y].dropna()
        bp = ax.boxplot(v, positions=[pos], widths=.7, showfliers=False, patch_artist=True)
        bp['boxes'][0].set_facecolor(colr); bp['medians'][0].set_color('k')
        pos += 1
    ticks.append(pos - 2); tl.append(lab[y].replace('\n', ' ')); pos += 1
ax.axhline(0, color='k', lw=.6)
ax.set_xticks(ticks); ax.set_xticklabels(tl, fontsize=8)
ax.set_ylabel('log2FC infected / mock')
from matplotlib.patches import Patch
ax.legend(handles=[Patch(fc=c, label=f'non-TEAD1 landscape: {a}') for a, c in zip(['none', 'low', 'high'], ['#BBBBBB', '#8DA0CB', '#C0392B'])],
          fontsize=7, loc='lower left')
ax.set_title('Small TEAD1 tercile, raw distributions', fontsize=9)
fig.tight_layout(); fig.savefig(OUT / 'fig_h2_transfer.png', dpi=220); plt.close(fig)

(OUT / 'report.txt').write_text('\n'.join(LOG) + '\n')
log('\ndone ->', OUT)
