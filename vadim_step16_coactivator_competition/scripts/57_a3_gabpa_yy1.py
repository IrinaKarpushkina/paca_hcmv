#!/usr/bin/env python3
"""Step 16, A3 - is the GABPA/YY1 promoter 'protection' a fact of its own, or a restatement of enhancer dependence / GC?

Step 11 (G1.1): genes with GABPA/YY1 k-mers in the core promoter (-250..+50) pay a smaller landscape penalty
(interaction motif x window size +0.19 [+0.10; +0.27] in HS68, +0.10..+0.17 in NHDF). Two alternative readings:
  (i)  motif genes are simply less enhancer-dependent (smaller E/(P+E)) -> 'protection' is the general rule restated;
  (ii) the motifs are GC-rich (CCGGAAG, GCCATnTT) and A2c showed a strong GC dependence of infection log-ratios, partly
       library GC bias -> 'protection' may be GC.
Test (ТЗ A3): stratify genes by deciles of enhancer dependence log(E/P) (monotone in E/(P+E) for any scale), compare motif
genes with the rest within strata, with and without GC controls; report the residual protection with 95% CI (HC3).

Variables (exactly step 11 where shared): E = summed HiChIP contact (sum_cc), P = sqrt(prom H3K27ac * prom ATAC) + 0.05,
base covariates logTPM, prom CpG o/e, log length, prom ATAC, prom H3K27ac, class, TEAD1 loss distal and promoter.
GC controls: GC and CpG o/e of the motif window (-250..+50), promoter GC (+/-1 kb, step 9), CGI flag (step 11 definition),
GC of the mature transcript (exons of the RefSeq NM_ transcript, longest per gene) - RNA-library GC bias acts on fragments.
Models per outcome (HS68 dRNA, NHDF total 72/96 h, TT 72/96 h):
  A  y ~ motif + decile FE + base                      (residual protection at matched enhancer dependence)
  B  A + GC controls
  IA y ~ motif x size + base   (step-11 form, size = log(1+n) in +/-100 kb window and log summed contact)
  IB IA + GC controls
Criterion (ТЗ): if the CI of the residual protection in B includes 0 -> the GABPA/YY1 point is struck from the confirmations.

Usage (repo root):  python3 vadim_step16_coactivator_competition/scripts/57_a3_gabpa_yy1.py
"""
import re
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm, twobitreader

R = Path('.').resolve(); OUT = R / 'vadim_step16_coactivator_competition' / 'results'
REP = OUT / 'report_a3_gabpa_yy1.txt'; REP.write_text('')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    with open(REP, 'a') as fh: fh.write(s + '\n')

G = pd.read_csv(R / 'vadim_step9_contact_vs_mark/results/genes_contact.tsv.gz', sep='\t')
for c in ['dT_dist', 'dT_prom', 'cls']: G[c] = G[c].fillna(0)
D = G[np.isfinite(G.dRNA) & (G.n_all >= 1)].copy()
BASE = ['logTPM', 'prom_CpG_oe', 'log_len', 'prom_ATAC', 'prom_K27', 'cls']; TE = ['dT_dist', 'dT_prom']
YS = [('dRNA', 'HS68'), ('y_total_72h', 'NHDF tot72'), ('y_total_96h', 'NHDF tot96'), ('y_TT_72h', 'NHDF TT72'), ('y_TT_96h', 'NHDF TT96')]
D['P'] = np.sqrt(D.prom_K27_UI_bw.clip(lower=0) * D.prom_ATAC_UI_bw.clip(lower=0)) + 0.05
D['lEP'] = np.log(D.sum_cc / D.P)
D['ln_win'] = np.log1p(D.n_distal_win)

# ------------------------------------------------------------------ motifs and GC of the core promoter (step 11 definitions)
tb = twobitreader.TwoBitFile(str(R / '_data_local/bw/hg19.2bit'))
comp = str.maketrans('ACGTN', 'TGCAN')
GABPA = re.compile(r'(?=(CCGGAAG|CTTCCGG))'); YY1 = re.compile(r'(?=(AA.ATGGCG|CGCCAT.TT|GCCATCTT|AAGATGGC))')
def promseq(r):
    t = int(r.gene_tss)
    if r.strand == '+': return tb[r.chr][max(0, t - 250):t + 50].upper()
    return tb[r.chr][max(0, t - 50):t + 250].upper()[::-1].translate(comp)
seqs = D.apply(promseq, axis=1)
D['n_GABPA'] = seqs.map(lambda s: len(GABPA.findall(s))); D['n_YY1'] = seqs.map(lambda s: len(YY1.findall(s)))
D['motif'] = ((D.n_GABPA > 0) | (D.n_YY1 > 0)).astype(float)
def gc_cpg(s):
    n = max(1, len(s) - s.count('N')); g, c = s.count('G'), s.count('C')
    return (g + c) / n, s.count('CG') * n / max(1, g * c)
gcw = seqs.map(gc_cpg); D['win_GC'] = gcw.map(lambda t: t[0]); D['win_CpG'] = gcw.map(lambda t: t[1])
D['CGI'] = ((D.prom_GC >= 0.55) & (D.prom_CpG_oe >= 0.6)).astype(float)

# ------------------------------------------------------------------ GC of the mature transcript
rg = pd.read_csv(R / '_data_local/bw/refGene.txt.gz', sep='\t', header=None, usecols=[1, 2, 3, 9, 10, 12],
                 names=['tx', 'chr', 'strand', 'eS', 'eE', 'gene'])
rg = rg[rg.tx.str.startswith('NM_') & rg.gene.isin(set(D.gene_name)) & rg.chr.isin(tb.keys())].copy()
def ex_gc(r):
    s = [int(x) for x in r.eS.strip(',').split(',')]; e = [int(x) for x in r.eE.strip(',').split(',')]
    q = ''.join(tb[r.chr][a:b] for a, b in zip(s, e)).upper(); n = max(1, len(q) - q.count('N'))
    return pd.Series(dict(mrna_len=len(q), mrna_GC=(q.count('G') + q.count('C')) / n))
rg = pd.concat([rg, rg.apply(ex_gc, axis=1)], axis=1).sort_values('mrna_len', ascending=False).drop_duplicates('gene')
D = D.merge(rg[['gene', 'mrna_GC']], left_on='gene_name', right_on='gene', how='left')
log(f'genes {len(D)}; motif genes {int(D.motif.sum())} ({D.motif.mean():.2f}); GABPA {(D.n_GABPA > 0).mean():.2f}, YY1 {(D.n_YY1 > 0).mean():.2f}; '
    f'mRNA GC available {D.mrna_GC.notna().mean():.2f}')
for c in ['win_GC', 'win_CpG', 'prom_GC', 'CGI', 'mrna_GC', 'lEP']:
    log(f'  {c:8s} motif {D.loc[D.motif == 1, c].mean():.3f}  others {D.loc[D.motif == 0, c].mean():.3f}')

GCC = ['win_GC', 'win_CpG', 'prom_GC', 'CGI', 'mrna_GC']
D['dec'] = pd.qcut(D.lEP, 10, labels=False)
DEC = pd.get_dummies(D.dec, prefix='d', drop_first=True).astype(float); D = pd.concat([D, DEC], axis=1); DC = list(DEC.columns)

def ols(y, xs, d=None):
    d = (D if d is None else d)[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    return sm.OLS(d[y], sm.add_constant(d[xs])).fit(cov_type='HC3'), len(d)
def est(m, k): ci = m.conf_int().loc[k]; return m.params[k], ci[0], ci[1], m.pvalues[k]

rows = []
for y, lab in YS:
    for spec, xs in [('A: motif + decile FE + base', ['motif'] + DC + BASE + TE),
                     ('B: A + GC controls', ['motif'] + DC + BASE + TE + GCC)]:
        m, n = ols(y, xs); b = est(m, 'motif')
        rows.append(dict(outcome=lab, test='residual protection at matched E/(P+E)', spec=spec, n=n, beta=b[0], lo=b[1], hi=b[2], p=b[3]))
    for size in ['ln_win', 'l_sum_cc']:
        D['_c'] = D[size] - D[size].mean(); D['_ix'] = D['_c'] * D.motif
        for spec, xs in [('IA: motif x size + base', ['_c', 'motif', '_ix'] + TE + BASE),
                         ('IB: IA + GC controls', ['_c', 'motif', '_ix'] + TE + BASE + GCC)]:
            m, n = ols(y, xs); b = est(m, '_ix')
            rows.append(dict(outcome=lab, test=f'motif x {size}', spec=spec, n=n, beta=b[0], lo=b[1], hi=b[2], p=b[3]))
    # same interaction, GC-matched: within terciles of core-promoter GC
    D['_c'] = D['ln_win'] - D['ln_win'].mean(); D['_ix'] = D['_c'] * D.motif
    D['gct'] = pd.qcut(D.win_GC, 3, labels=False)
    for t in range(3):
        m, n = ols(y, ['_c', 'motif', '_ix'] + TE + BASE + GCC, D[D.gct == t]); b = est(m, '_ix')
        rows.append(dict(outcome=lab, test='motif x ln_win', spec=f'IB within core-GC tercile {t + 1}', n=n, beta=b[0], lo=b[1], hi=b[2], p=b[3]))
T = pd.DataFrame(rows); T.to_csv(OUT / 'a3_gabpa_yy1.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 60)
log('\n' + T.to_string(index=False, float_format=lambda v: f'{v:+.3f}'))

# within-decile differences (HS68), residualised on base + GC controls, for the figure
cur = []
for y, lab in YS:
    d = D[[y, 'motif', 'dec'] + BASE + TE + GCC].replace([np.inf, -np.inf], np.nan).dropna()
    for spec, xs in [('base', BASE + TE), ('base + GC', BASE + TE + GCC)]:
        res = sm.OLS(d[y], sm.add_constant(d[xs])).fit().resid
        for k in range(10):
            a, b = res[(d.dec == k) & (d.motif == 1)], res[(d.dec == k) & (d.motif == 0)]
            se = np.sqrt(a.var() / len(a) + b.var() / len(b))
            cur.append(dict(outcome=lab, spec=spec, decile=k + 1, diff=a.mean() - b.mean(), lo=a.mean() - b.mean() - 1.96 * se,
                            hi=a.mean() - b.mean() + 1.96 * se, n_motif=len(a), n_other=len(b)))
C = pd.DataFrame(cur); C.to_csv(OUT / 'a3_within_decile.tsv', sep='\t', index=False)

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 3, figsize=(13, 4))
ax = axs[0]; q = C[C.outcome == 'HS68']
for spec, col, off in [('base', '0.5', -0.12), ('base + GC', '#b85c00', 0.12)]:
    r = q[q.spec == spec]; ax.errorbar(r.decile + off, r['diff'], yerr=[r['diff'] - r.lo, r.hi - r['diff']], fmt='o', ms=4, capsize=2, color=col, label=spec)
ax.axhline(0, color='k', lw=0.7); ax.set_xlabel('decile of enhancer dependence log(E/P)'); ax.set_ylabel('ΔRNA, motif − other genes (residual, log2)')
ax.set_title('HS68: GABPA/YY1 promoters within strata', fontsize=10); ax.legend(fontsize=7, frameon=False)
for ax, test, ttl in [(axs[1], 'residual protection at matched E/(P+E)', 'residual protection (main effect)'),
                      (axs[2], 'motif x ln_win', 'penalty modification (motif × window size)')]:
    q = T[(T.test == test) & ~T.spec.str.contains('tercile')]
    labs = [o for _, o in YS]
    for i, o in enumerate(labs):
        for spec, col, off in [(q.spec.unique()[0], '0.5', -0.12), (q.spec.unique()[1], '#b85c00', 0.12)]:
            r = q[(q.outcome == o) & (q.spec == spec)].iloc[0]
            ax.errorbar(r.beta, i + off, xerr=[[r.beta - r.lo], [r.hi - r.beta]], fmt='o', ms=4, capsize=2, color=col,
                        label=spec if i == 0 else None)
    ax.axvline(0, color='k', lw=0.7); ax.set_yticks(range(len(labs))); ax.set_yticklabels(labs); ax.invert_yaxis()
    ax.set_xlabel('coefficient (log2), 95% CI'); ax.set_title(ttl, fontsize=10); ax.legend(fontsize=7, frameon=False, loc='lower right')
fig.suptitle('A3. GABPA/YY1 core-promoter motifs: protection at matched enhancer dependence, with and without GC controls '
             '(core window GC/CpG, promoter GC, CGI, mRNA GC)', fontsize=9)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(OUT / 'fig_a3_gabpa_yy1.png', dpi=200); log('wrote fig_a3_gabpa_yy1.png')
