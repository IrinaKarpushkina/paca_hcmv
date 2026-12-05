#!/usr/bin/env python3
"""Step 16, A1a - composition-robust distal-minus-promoter differential of H3K27ac and ATAC, per replicate.

Inventory facts this script rests on (see README section 1):
  * GEO bigWigs GSE254734/GSE254736: ENCODE pipeline, Bowtie2 -> hg19 ONLY, Picard dedup,
    deepTools bamCoverage --normalizeUsing BPM --binSize 10. No spike-in of any kind.
  * Viral reads therefore are NOT in the BPM denominator. The 'viral dilution' expectation
    log2(1 - phi) applies only to a counterfactual normalisation over all reads; for BPM it is 0.
  * BPM is still a closed composition over the host genome: any uniform change of host signal
    is invisible. The identifiable quantity is a DIFFERENCE between region classes.

What it does
  1. Same regions as step 8 (28b_bpm_audit.py): 44 012 active distal elements, one promoter per
     RefSeq NM_ gene (TSS +/- 1 kb), split into housekeeping (HRT Atlas) and other.
  2. Mean BPM per bp for each of the 8 libraries (cached to results/a1_region_signal_per_rep.tsv.gz,
     reused by A2).
  3. For each of the 4 UI x HCMV replicate pairings: median log2FC per class and the differentials
     distal - prom_other and distal - prom_HK. Two selection rules for 'regions with real signal'
     (top half of the class by UI signal):
        same  - selection on the mean of both UI replicates, as in step 8 (prone to regression to the mean);
        split - selection on the OTHER UI replicate than the one used in log2FC.
  4. CI: hierarchical bootstrap (replicate pairing drawn at random, then regions resampled within class).
     With two replicates per condition the replicate level is thin; the 4 pairings are reported too.
  5. Counterfactual composition shift log2((1 - phi_HCMV)/(1 - phi_UI)) from the step-8 DANA job,
     plotted next to the measured values.

Run from the repo root:
  python3 vadim_step16_coactivator_competition/scripts/50_a1_element_differential.py [B=2000]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

R = Path('.').resolve()
BW = R / '_data_local' / 'bw'
OUT = R / 'vadim_step16_coactivator_competition' / 'results'; OUT.mkdir(parents=True, exist_ok=True)
B = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
PS = 0.05                                   # pseudocount, BPM per bp, as step 8
rng = np.random.default_rng(16)
REP = OUT / 'report_a1_element_differential.txt'; REP.write_text('')

def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    with open(REP, 'a') as fh: fh.write(s + '\n')

LIB = {
    'ATAC': dict(UI=['GSM8056975_ATAC_HS68_UI_rep1', 'GSM8056976_ATAC_HS68_UI_rep2'],
                 HCMV=['GSM8056977_ATAC_HS68_HCMV_rep1', 'GSM8056978_ATAC_HS68_HCMV_rep2']),
    'H3K27ac': dict(UI=['GSM8056987_H3K27ac_ChIP_HS68_UI_rep1', 'GSM8056988_H3K27ac_ChIP_HS68_UI_rep2'],
                    HCMV=['GSM8056989_H3K27ac_ChIP_HS68_HCMV_rep1', 'GSM8056990_H3K27ac_ChIP_HS68_HCMV_rep2']),
}
CHR = {f'chr{c}' for c in list(range(1, 23)) + ['X']}
CLS = ['distal_active', 'prom_other', 'prom_HK']

# ------------------------------------------------------------------ regions (identical to step 8)
el = pd.read_csv(R / 'vadim_step1_distal_landscape/results/distal_elements_UI.tsv.gz', sep='\t')
el = el[el.active & el.chr.isin(CHR)][['chr', 'start', 'end', 'element_id']].copy(); el['cls'] = 'distal_active'
rg = pd.read_csv(BW / 'refGene.txt.gz', sep='\t', header=None, usecols=[1, 2, 3, 4, 5, 12],
                 names=['tx', 'chr', 'strand', 'txS', 'txE', 'gene'])
rg = rg[rg.tx.str.startswith('NM_') & rg.chr.isin(CHR)]
rg['tss'] = np.where(rg.strand == '+', rg.txS, rg.txE)
hk = pd.read_csv(R / '_data_local/ext/HRT_Atlas_Housekeeping_GenesHuman.csv', sep=';')
hk_tx = set(hk.Refseq.dropna()); hk_gene = set(hk['Gene.name'].dropna())
rg['hk'] = rg.tx.str.split('.').str[0].isin(hk_tx)
rg = rg.sort_values(['gene', 'hk'], ascending=[True, False]).drop_duplicates('gene')
pr = pd.DataFrame(dict(chr=rg.chr, start=(rg.tss - 1000).clip(lower=0), end=rg.tss + 1000,
                       cls=np.where(rg.gene.isin(hk_gene), 'prom_HK', 'prom_other'), gene=rg.gene))
reg = pd.concat([el, pr], ignore_index=True).sort_values(['chr', 'start']).reset_index(drop=True)
log('regions: ' + '  '.join(f'{c}={int((reg.cls == c).sum())}' for c in CLS))

# ------------------------------------------------------------------ per-library signal (cached)
CACHE = OUT / 'a1_region_signal_per_rep.tsv.gz'
libs = [n for d in LIB.values() for v in d.values() for n in v]
sig = None
if CACHE.exists():
    try:
        sig = pd.read_csv(CACHE, sep='\t')
        assert len(sig) == len(reg) and (sig.start.values == reg.start.values).all() and all(n in sig for n in libs)
        log(f'signal: loaded cache {CACHE.name}')
    except Exception as e:                      # truncated or stale cache -> rebuild (file is overwritten)
        log(f'signal: cache unusable ({type(e).__name__}), rebuilding'); sig = None
if sig is None:
    sig = reg.copy(); L = (reg.end - reg.start).to_numpy()
    for n in libs:
        b = pyBigWig.open(str(BW / f'{n}.hg19.bw')); out = np.zeros(len(reg))
        for i, (c, s, e) in enumerate(zip(reg.chr, reg.start, reg.end)):
            iv = b.intervals(c, int(s), int(e)) or []
            out[i] = sum(v * (min(e, ie) - max(s, is_)) for is_, ie, v in iv)
        b.close(); sig[n] = out / L; log(f'  read {n}')
    sig.to_csv(CACHE, sep='\t', index=False)

cls = sig.cls.to_numpy()
M = {c: cls == c for c in CLS}

# ------------------------------------------------------------------ point estimates per pairing
def lfc(a, ui, hc): return np.log2((sig[hc].to_numpy() + PS) / (sig[ui].to_numpy() + PS))

def selected(assay, i_ui, rule):
    """boolean mask per class: top half of the class by UI signal under the selection rule."""
    U = LIB[assay]['UI']
    if rule == 'same': s = (sig[U[0]].to_numpy() + sig[U[1]].to_numpy()) / 2
    else:              s = sig[U[1 - i_ui]].to_numpy()        # the other UI replicate
    out = {}
    for c in CLS:
        m = M[c]; out[c] = m & (s >= np.median(s[m]))
    return out

rows, store = [], {}
for assay, d in LIB.items():
    for rule in ['same', 'split']:
        for i in range(2):
            for j in range(2):
                x = lfc(assay, d['UI'][i], d['HCMV'][j]); sel = selected(assay, i, rule)
                med = {c: np.median(x[sel[c]]) for c in CLS}
                store[(assay, rule, i, j)] = {c: x[sel[c]] for c in CLS}
                rows.append(dict(assay=assay, rule=rule, UI_rep=i + 1, HCMV_rep=j + 1,
                                 **{f'med_{c}': med[c] for c in CLS},
                                 diff_vs_prom_other=med['distal_active'] - med['prom_other'],
                                 diff_vs_prom_HK=med['distal_active'] - med['prom_HK']))
pair = pd.DataFrame(rows); pair.to_csv(OUT / 'a1_pairings.tsv', sep='\t', index=False)
log('\nPer replicate pairing (median log2 HCMV/UI, top half of class by UI):')
log(pair.to_string(index=False, float_format=lambda v: f'{v:+.3f}'))

# ------------------------------------------------------------------ hierarchical bootstrap
def boot(assay, rule):
    keys = [(assay, rule, i, j) for i in range(2) for j in range(2)]
    res = {k: [] for k in ['distal_active', 'prom_other', 'prom_HK', 'd_other', 'd_HK']}
    pick = rng.integers(0, 4, B)
    for kk in range(4):
        nb = int((pick == kk).sum())
        if nb == 0: continue
        vals = store[keys[kk]]; meds = {}
        for c in CLS:
            v = vals[c]; mm = np.empty(nb)
            for s0 in range(0, nb, 200):                    # chunks keep memory small
                e0 = min(nb, s0 + 200)
                idx = rng.integers(0, len(v), (e0 - s0, len(v)))
                mm[s0:e0] = np.median(v[idx], axis=1)
            meds[c] = mm; res[c].append(mm)
        res['d_other'].append(meds['distal_active'] - meds['prom_other'])
        res['d_HK'].append(meds['distal_active'] - meds['prom_HK'])
    return {k: np.concatenate(v) for k, v in res.items()}

summ = []
for assay in LIB:
    for rule in ['same', 'split']:
        bt = boot(assay, rule); P = pair[(pair.assay == assay) & (pair.rule == rule)]
        for k, col in [('distal_active', 'med_distal_active'), ('prom_other', 'med_prom_other'),
                       ('prom_HK', 'med_prom_HK'), ('d_other', 'diff_vs_prom_other'), ('d_HK', 'diff_vs_prom_HK')]:
            lo, hi = np.percentile(bt[k], [2.5, 97.5])
            summ.append(dict(assay=assay, rule=rule, quantity=k, estimate=P[col].mean(),
                             pairing_min=P[col].min(), pairing_max=P[col].max(), ci_lo=lo, ci_hi=hi))
S = pd.DataFrame(summ)

# ------------------------------------------------------------------ composition counterfactual
vf = pd.read_csv(R / 'vadim_step8_normalisation/results/dana_324408/viral_fraction.tsv', sep='\t')
vf = vf.groupby('sample')[['viral_q30', 'chrM_q30', 'host_nuc_q30']].sum()
vf['phi'] = vf.viral_q30 / vf.sum(axis=1)
comp = []
for assay, pre in [('ATAC', 'ATAC'), ('H3K27ac', 'K27')]:
    ui = vf.loc[[f'{pre}_UI_rep1', f'{pre}_UI_rep2'], 'phi'].to_numpy()
    hc = vf.loc[[f'{pre}_HCMV_rep1', f'{pre}_HCMV_rep2'], 'phi'].to_numpy()
    sh = np.array([np.log2((1 - h) / (1 - u)) for u in ui for h in hc])
    comp.append(dict(assay=assay, phi_HCMV_rep1=hc[0], phi_HCMV_rep2=hc[1],
                     shift_if_viral_in_denominator=sh.mean(), shift_min=sh.min(), shift_max=sh.max(),
                     shift_for_BPM_hg19_only=0.0))
C = pd.DataFrame(comp); C.to_csv(OUT / 'a1_composition_expectation.tsv', sep='\t', index=False)
for _, c in C.iterrows():
    S.loc[len(S)] = dict(assay=c.assay, rule='counterfactual', quantity='log2(1-phi)', estimate=c.shift_if_viral_in_denominator,
                         pairing_min=c.shift_min, pairing_max=c.shift_max, ci_lo=c.shift_min, ci_hi=c.shift_max)
S.to_csv(OUT / 'a1_summary.tsv', sep='\t', index=False)
log('\nSummary (estimate = mean over 4 pairings; CI = hierarchical bootstrap, B=%d):' % B)
log(S.to_string(index=False, float_format=lambda v: f'{v:+.3f}'))
log('\nViral read fraction (q30, step-8 DANA job 324408) and the shift it would cause if viral reads were in the denominator:')
log(C.to_string(index=False, float_format=lambda v: f'{v:+.3f}'))

# ------------------------------------------------------------------ distal elements, per replicate, for A2
D = sig[M['distal_active']][['element_id', 'chr', 'start', 'end'] + libs].copy()
D.to_csv(OUT / 'a1_distal_per_rep.tsv.gz', sep='\t', index=False)

# ------------------------------------------------------------------ figure
lab = {'distal_active': 'Distal\nactive', 'prom_other': 'Promoters\n(other)', 'prom_HK': 'Promoters\n(housekeeping)',
       'd_other': 'Distal −\npromoters\n(other)', 'd_HK': 'Distal −\npromoters\n(HK)'}
fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for ax, assay in zip(axs, LIB):
    c = C[C.assay == assay].iloc[0]
    ax.axhspan(c.shift_min, c.shift_max, color='0.85', zorder=0)
    ax.axhline(c.shift_if_viral_in_denominator, color='0.5', lw=1, ls='--', zorder=1)
    ax.text(-0.45, c.shift_if_viral_in_denominator + 0.03, 'expected if viral reads were in the denominator '
            f'(φ = {c.phi_HCMV_rep1:.2f}/{c.phi_HCMV_rep2:.2f})', fontsize=7, ha='left', va='bottom', color='0.35')
    ax.set_xlim(-0.5, 4.5); ax.set_ylim(-1.55, 0.95)
    ax.axhline(0, color='k', lw=0.8)
    ax.text(4.45, 0.03, 'expected under BPM on hg19 only (actual GEO processing)', fontsize=7, ha='right', va='bottom')
    for x, q in enumerate(['distal_active', 'prom_other', 'prom_HK', 'd_other', 'd_HK']):
        for off, rule, mk in [(-0.12, 'same', 'o'), (0.12, 'split', 's')]:
            r = S[(S.assay == assay) & (S.rule == rule) & (S.quantity == q)].iloc[0]
            ax.errorbar(x + off, r.estimate, yerr=[[r.estimate - r.ci_lo], [r.ci_hi - r.estimate]],
                        fmt=mk, ms=5, capsize=2, color='#1f4e79' if q.startswith('d_') else '#b85c00',
                        mfc='white' if rule == 'same' else None)
    ax.axvline(2.5, color='0.7', lw=0.6)
    ax.set_xticks(range(5)); ax.set_xticklabels([lab[q] for q in ['distal_active', 'prom_other', 'prom_HK', 'd_other', 'd_HK']], fontsize=8)
    ax.set_title(assay, fontsize=10)
axs[0].set_ylabel('log2 HCMV / UI (median, BPM)')
h = [plt.Line2D([], [], marker='o', ls='', mfc='white', color='k', label='selection on both UI replicates (step 8)'),
     plt.Line2D([], [], marker='s', ls='', color='k', label='selection on the other UI replicate')]
fig.legend(handles=h, loc='lower center', ncol=2, fontsize=8, frameon=False)
fig.suptitle('A1. Per-class change and composition-robust differential (95% CI: replicate pairing + regions)', fontsize=10)
fig.tight_layout(rect=(0, 0.06, 1, 0.95))
fig.savefig(OUT / 'fig_a1_element_differential.png', dpi=200)
log('\nwrote a1_pairings.tsv, a1_summary.tsv, a1_composition_expectation.tsv, a1_distal_per_rep.tsv.gz, fig_a1_element_differential.png')
