#!/usr/bin/env python3
"""Step 24 — GC control and motifs for non-TEAD1 elements (continues step 23, H1.8).

Why: in step 23 the change of non-TEAD1 elements correlates with GC content (Spearman ~0.6), and
sub-threshold TEAD1 signal is higher in AT-rich elements. All three assays' LFCs (ATAC, H3K27ac,
TEAD1 ChIP) depend on GC, so GC may be biology (AT-rich enhancers vs CpG-rich elements) or a
technical library bias; with the authors' DiffBind LFCs we cannot tell. Therefore every test is
repeated with GC/CpG adjustment or GC matching.

Needs: hg19.2bit (UCSC), twoBitToFa and HOMER (findMotifs.pl) on PATH — env HOMER_BIN, GENOME_2BIT.
Inputs: step 23 outputs (nonTEAD1_elements.tsv.gz, elements_annotated.tsv.gz),
        step 21 DESeq2 tables (vadim_step3_nhdf_external/results/step21_nhdf_de/),
        eLife 101578 supp11 (HS68 DE) at SUPP11.
"""
import os, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr

R = Path(os.environ.get('REPO', '.'))
S4 = R / 'vadim_step4_nontead1_elements' / 'results'
WORK = Path(os.environ.get('WORK', S4 / 'motif_work')); WORK.mkdir(parents=True, exist_ok=True)
HB = os.environ.get('HOMER_BIN', '')
TWOBIT = os.environ.get('GENOME_2BIT', 'hg19.2bit')
SUPP11 = os.environ.get('SUPP11', 'elife-101578-supp11-v1.xlsx')
exe = lambda x: str(Path(HB) / x) if HB else x
LOG = []
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.append(s)

def fasta(bed, fa):
    subprocess.run([exe('twoBitToFa'), f'-bed={bed}', TWOBIT, str(fa)], check=True)

def composition(fa):
    out = {}
    for blk in open(fa).read().split('>')[1:]:
        h, _, s = blk.partition('\n'); s = s.replace('\n', '').upper(); n = len(s) - s.count('N')
        g, c = s.count('G'), s.count('C')
        out[h.strip()] = ((g + c) / max(n, 1), s.count('CG') * n / max(c * g, 1))
    return out

# ------------------------------------------------------------------ GC / CpG per element
d = pd.read_csv(S4 / 'nonTEAD1_elements.tsv.gz', sep='\t')
d['mid'] = (d.start + d.end) // 2
d[['chr', 'start', 'end', 'element_id']].to_csv(WORK / 'full.bed', sep='\t', header=False, index=False)
pd.DataFrame({'c': d.chr, 's': d.mid - 150, 'e': d.mid + 150, 'n': d.element_id}).to_csv(WORK / 'c300.bed', sep='\t', header=False, index=False)
fasta(WORK / 'full.bed', WORK / 'full.fa'); fasta(WORK / 'c300.bed', WORK / 'c300.fa')
full, c300 = composition(WORK / 'full.fa'), composition(WORK / 'c300.fa')
d['GC'] = d.element_id.map(lambda k: full[k][0]); d['CpG_oe'] = d.element_id.map(lambda k: full[k][1])
d['GC300'] = d.element_id.map(lambda k: c300[k][0])
X = pd.read_csv(S4 / 'elements_annotated.tsv.gz', sep='\t')
T = X[X.TEAD1_peak].copy()
T[['chr', 'start', 'end', 'element_id']].to_csv(WORK / 'tead.bed', sep='\t', header=False, index=False)
fasta(WORK / 'tead.bed', WORK / 'tead.fa'); tc = composition(WORK / 'tead.fa'); T['GC'] = T.element_id.map(lambda k: tc[k][0])
log('GC dependence of DiffBind LFC (Spearman):')
log('  non-TEAD1 elements: ' + ', '.join(f'{c} {spearmanr(d.GC, d[c], nan_policy="omit").statistic:+.2f}' for c in ('dATAC', 'dK27', 'dAct')))
log('  TEAD1 elements:     ' + ', '.join(f'{c} {spearmanr(T.GC, T[c], nan_policy="omit").statistic:+.2f}' for c in ('dATAC', 'dK27', 'dT')))
log(f'  sub-threshold TEAD1 signal vs GC: {spearmanr(d.GC, d.TEAD1_signal).statistic:+.2f}')

# ------------------------------------------------------------------ V2 tests with GC adjustment
adj = 'GC + I(GC**2) + CpG_oe + logATAC + logK27 + CTCF_peak'
rows = []
for nm, form in (('hidden TEAD1, no GC', 'dAct ~ logTEAD1 + logATAC + logK27 + CTCF_peak'),
                 ('hidden TEAD1, + GC/CpG', f'dAct ~ logTEAD1 + {adj}')):
    m = smf.ols(form, data=d).fit(cov_type='HC3')
    rows.append(dict(test=nm, term='logTEAD1', beta=m.params['logTEAD1'], lo=m.conf_int().loc['logTEAD1', 0],
                     hi=m.conf_int().loc['logTEAD1', 1], p=m.pvalues['logTEAD1'], R2=m.rsquared, n=int(m.nobs)))
d['GCq'] = pd.qcut(d.GC, 5, labels=False) + 1
gq = d.groupby('GCq').apply(lambda s: pd.Series(dict(GC_lo=s.GC.min(), GC_hi=s.GC.max(), n=len(s),
                                                     rho_TEAD1_dAct=spearmanr(s.TEAD1_signal, s.dAct).statistic)))
dn = d.dropna(subset=['near_dT']).copy()
dn['near_bin'] = pd.Categorical(dn.near_bin, ['>100kb', '20-100kb', '5-20kb', '<5kb'])
m = smf.ols(f'dAct ~ near_dT * C(near_bin) + logTEAD1 + {adj}', data=dn).fit(cov_type='HC3')
b0 = m.params['near_dT']
for lvl in ['>100kb', '20-100kb', '5-20kb', '<5kb']:
    t = f'near_dT:C(near_bin)[T.{lvl}]'
    rows.append(dict(test='neighbourhood slope, + GC/CpG', term=f'near_dT @ {lvl}', beta=b0 + (m.params[t] if t in m.params else 0),
                     lo=np.nan, hi=np.nan, p=m.pvalues[t] if t in m.params else m.pvalues['near_dT'], R2=m.rsquared, n=int(m.nobs)))
N = d.merge(X[['element_id', 'gene_dRNA', 'hub_dT', 'linked']], on='element_id', suffixes=('', '_x'))
N = N[N.linked == True].copy(); N['has_hubT'] = N.hub_dT.notna().astype(int); N['hub_dT0'] = N.hub_dT.fillna(0)
m = smf.ols(f'dAct ~ gene_dRNA + has_hubT + hub_dT0 + logTEAD1 + {adj}', data=N).fit(cov_type='HC3')
for t in ('hub_dT0', 'gene_dRNA'):
    rows.append(dict(test='hub vs echo, + GC/CpG', term=t, beta=m.params[t], lo=m.conf_int().loc[t, 0],
                     hi=m.conf_int().loc[t, 1], p=m.pvalues[t], R2=m.rsquared, n=int(m.nobs)))
for nm, sub in (('TEAD1 hub', N[N.has_hubT == 1]), ('no TEAD1 hub', N[N.has_hubT == 0])):
    m = smf.ols('dAct ~ gene_dRNA + GC + I(GC**2) + CpG_oe + logATAC + logK27', data=sub).fit(cov_type='HC3')
    rows.append(dict(test=f'echo slope ({nm}), + GC/CpG', term='gene_dRNA', beta=m.params['gene_dRNA'],
                     lo=m.conf_int().loc['gene_dRNA', 0], hi=m.conf_int().loc['gene_dRNA', 1],
                     p=m.pvalues['gene_dRNA'], R2=m.rsquared, n=int(m.nobs)))
GT = pd.DataFrame(rows); GT.to_csv(S4 / 'gc_adjusted_tests.tsv', sep='\t', index=False)
log('\nGC-adjusted tests:'); log(GT.round(3).to_string(index=False))
log('\nhidden TEAD1 vs dAct within GC quintiles:'); log(gq.round(3).to_string())

# ------------------------------------------------------------------ motifs: falling vs stable, GC-matched, no CTCF peaks
def matched_sets(pool, name):
    q1, q3 = pool.dAct.quantile([.25, .75])
    f, s = pool[pool.dAct <= q1].copy(), pool[pool.dAct >= q3].copy()
    bins = np.arange(0, 1.0001, 0.02); f['b'] = np.digitize(f.GC300, bins); s['b'] = np.digitize(s.GC300, bins)
    F, Sx = [], []
    for b in sorted(set(f.b) & set(s.b)):
        a, c = f[f.b == b], s[s.b == b]; n = min(len(a), len(c))
        F.append(a.sample(n, random_state=int(b))); Sx.append(c.sample(n, random_state=int(b) + 100))
    F, Sx = pd.concat(F), pd.concat(Sx)
    for sub, tag in ((F, 'fall'), (Sx, 'stable')):
        pd.DataFrame({'c': sub.chr, 's': sub.mid - 150, 'e': sub.mid + 150, 'n': sub.element_id}).to_csv(
            WORK / f'{name}_{tag}.bed', sep='\t', header=False, index=False)
        fasta(WORK / f'{name}_{tag}.bed', WORK / f'{name}_{tag}.fa')
    log(f'{name}: {len(F)} falling vs {len(Sx)} stable; GC {F.GC300.mean():.3f} vs {Sx.GC300.mean():.3f}; '
        f'median dAct {F.dAct.median():+.2f} vs {Sx.dAct.median():+.2f}')
    return len(F)

pool = d[~d.CTCF_peak].dropna(subset=['dAct', 'GC300'])
log('\nMotif sets (centre ±150 bp, GC-matched in 0.02 bins, CTCF-peak elements excluded):')
matched_sets(pool, 'G1_all')
far = pool[(pool.TEAD1_signal <= pool.TEAD1_signal.median()) & ((pool.near_dist > 20000) | (pool.near_dT > -0.75))]
matched_sets(far, 'G2_noTEAD')
runs = [('G1_all', 'fall', 'stable'), ('G2_noTEAD', 'fall', 'stable'), ('G2_noTEAD', 'stable', 'fall')]
res = []
for name, tgt, bg in runs:
    out = WORK / f'homer_{name}_{tgt}_vs_{bg}'
    subprocess.run([exe('findMotifs.pl'), str(WORK / f'{name}_{tgt}.fa'), 'fasta', str(out), '-fasta',
                    str(WORK / f'{name}_{bg}.fa'), '-nomotif', '-p', os.environ.get('THREADS', '8')],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    k = pd.read_csv(out / 'knownResults.txt', sep='\t')
    k.columns = ['motif', 'consensus', 'p', 'logp', 'q', 'n_tgt', 'pct_tgt', 'n_bg', 'pct_bg']
    k['motif_short'] = k.motif.str.split('/').str[0]; k['set'] = f'{name}: {tgt} vs {bg}'
    res.append(k)
K = pd.concat(res); K.to_csv(S4 / 'homer_known_all.tsv', sep='\t', index=False)
show = ['Twist(bHLH)', 'Twist2(bHLH)', 'TCF4(bHLH)', 'Pitx1:Ebox(Homeobox,bHLH)', 'CEBP(bZIP)', 'CEBP:AP1(bZIP)',
        'HLF(bZIP)', 'TEAD1(TEAD)', 'TEAD(TEA)', 'Fra1(bZIP)', 'AP-1(bZIP)', 'JunB(bZIP)', 'Atf3(bZIP)', 'NFkB-p65(RHD)']
sel = K[K.motif_short.isin(show)][['set', 'motif_short', 'pct_tgt', 'pct_bg', 'p', 'q']]
sel.to_csv(S4 / 'homer_key_motifs.tsv', sep='\t', index=False)
log('\nKey known motifs (HOMER, hypergeometric; % of target vs background sequences):')
for st, sub in sel.groupby('set', sort=False):
    log(f'  {st}'); log(sub.drop(columns='set').to_string(index=False))
for st, sub in K.groupby('set', sort=False):
    log(f'  top-8 {st}: ' + '; '.join(f'{r.motif_short} {r.pct_tgt}/{r.pct_bg} q={r.q}' for r in sub.head(8).itertuples()))

# ------------------------------------------------------------------ expression of the motif-matched TFs
tfs = ['TWIST1', 'TWIST2', 'TCF4', 'TCF12', 'PRRX1', 'CEBPB', 'CEBPD', 'CEBPA', 'ATF3', 'FOS', 'FOSL1', 'JUNB', 'TEAD1', 'YAP1', 'WWTR1']
hs = pd.concat([pd.read_excel(SUPP11, sheet_name=s) for s in ('DEG', 'Insignificant', 'Low Count')]).drop_duplicates('gene_name').set_index('gene_name')
tf = pd.DataFrame(index=tfs); tf['HS68_48h'] = hs.reindex(tfs).log2FoldChange; tf['HS68_class'] = hs.reindex(tfs).classification
D21 = R / 'vadim_step3_nhdf_external' / 'results' / 'step21_nhdf_de'
for k in ('total_72h', 'total_96h', 'TT_72h', 'TT_96h'):
    x = pd.read_csv(D21 / f'deseq2_{k}.tsv.gz', sep='\t').drop_duplicates('symbol').set_index('symbol')
    tf[k] = x.reindex(tfs).lfc_shrunk; tf[k + '_padj'] = x.reindex(tfs).padj
tf.to_csv(S4 / 'tf_expression.tsv', sep='\t')
log('\nExpression of motif-matched TFs (HS68 supp11 LFC; NHDF apeglm LFC):')
log(tf[['HS68_48h', 'HS68_class', 'total_72h', 'total_96h', 'TT_96h']].round(2).to_string())

# ------------------------------------------------------------------ figure
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 13, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={'width_ratios': [1.15, 1]})
g2 = K[K.set == 'G2_noTEAD: fall vs stable'].set_index('motif_short')
mots = [('Twist(bHLH)', 'TWIST (E-box)'), ('TCF4(bHLH)', 'TCF4 (E-box)'), ('CEBP(bZIP)', 'C/EBP'),
        ('TEAD1(TEAD)', 'TEAD'), ('Fra1(bZIP)', 'AP-1 (FRA1)')]
y = np.arange(len(mots))
pf = [float(str(g2.loc[m, 'pct_tgt']).rstrip('%')) for m, _ in mots]
ps = [float(str(g2.loc[m, 'pct_bg']).rstrip('%')) for m, _ in mots]
ax[0].barh(y + 0.2, pf, 0.4, color='#C0392B', label='elements that lose activity')
ax[0].barh(y - 0.2, ps, 0.4, color='#7F8C8D', label='elements that keep / gain activity')
g2r = K[K.set == 'G2_noTEAD: stable vs fall'].set_index('motif_short')
for i, (m, _) in enumerate(mots):
    q, qr = g2.loc[m, 'q'], g2r.loc[m, 'q']
    lab = f'q={q:.1g} (falling)' if q < 0.05 else (f'q={qr:.1g} (stable)' if qr < 0.05 else 'n.s.')
    ax[0].text(max(pf[i], ps[i]) + 1, i, lab, va='center', fontsize=11)
ax[0].set_yticks(y); ax[0].set_yticklabels([l for _, l in mots]); ax[0].invert_yaxis()
ax[0].set_xlabel('% of sequences with motif', labelpad=2)
nG2 = len(open(WORK / 'G2_noTEAD_fall.bed').read().splitlines())
ax[0].set_title(f'Non-TEAD1 elements away from TEAD1 loss,\nGC-matched ({nG2} vs {nG2})', fontsize=12)
ax[0].legend(frameon=False, fontsize=10, loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=2)
ax[0].set_xlim(0, 62)
genes = ['TWIST2', 'TWIST1', 'TCF4', 'PRRX1', 'CEBPD', 'ATF3', 'TEAD1']
cols = [('HS68_48h', 'HS68 48 h', '#444444'), ('total_96h', 'NHDF total 96 h', '#4C78A8'), ('TT_96h', 'NHDF TT-seq 96 h', '#E45756')]
xx = np.arange(len(genes))
for j, (c, lab, col) in enumerate(cols):
    ax[1].bar(xx + (j - 1) * 0.27, tf.loc[genes, c], 0.27, color=col, label=lab)
ax[1].axhline(0, c='k', lw=.7); ax[1].set_xticks(xx); ax[1].set_xticklabels(genes, rotation=30)
ax[1].set_ylabel('log2FC infected / mock'); ax[1].legend(frameon=False, fontsize=10)
ax[1].set_title('The matching transcription factors', fontsize=12)
fig.tight_layout(); fig.savefig(S4 / 'fig_step24_motifs_TFs.png', dpi=200); plt.close(fig)
d.to_csv(S4 / 'nonTEAD1_elements_GC.tsv.gz', sep='\t', index=False, compression='gzip')
(S4 / 'report_step24.txt').write_text('\n'.join(LOG) + '\n')
log('done')
