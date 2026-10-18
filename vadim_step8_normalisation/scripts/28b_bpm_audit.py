#!/usr/bin/env python3
"""Step 8, stage 2a - what the GEO normalisation (BPM on hg19-only alignments) can and cannot hide.

GEO bigWigs of GSE254741 were made with bowtie2 -> hg19 only, deepTools bamCoverage --normalizeUsing BPM.
Viral reads do not enter the hg19 denominator, so 'viral load dilutes host signal' is not how a
global drop could arise here. With BPM the genome-wide total is fixed, so a median per-element drop
of ~1 log2 must mean signal moved somewhere: into background (lower FRiP), into promoters, or into
induced elements. This script measures where.

Per library: share of the genome-wide BPM signal in active distal elements (44 012), in all
promoters (TSS +/-1 kb), in housekeeping promoters (HRT Atlas), and in the rest (background).
Per region class: log2 HCMV/UI of summed signal (mean of replicates).

Run from the repo root:  python3 vadim_step8_normalisation/scripts/28b_bpm_audit.py
"""
import gzip
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig

R = Path('.').resolve()
BW = R / '_data_local' / 'bw'
OUT = R / 'vadim_step8_normalisation' / 'results'; OUT.mkdir(parents=True, exist_ok=True)
REP = OUT / 'report_bpm_audit.txt'; REP.write_text('')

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

# ---------------------------------------------------------------- regions
el = pd.read_csv(R / 'vadim_step1_distal_landscape/results/distal_elements_UI.tsv.gz', sep='\t')
el = el[el.active & el.chr.isin(CHR)][['chr', 'start', 'end']].copy(); el['cls'] = 'distal_active'

rg = pd.read_csv(R / '_data_local/bw/refGene.txt.gz', sep='\t', header=None, usecols=[1, 2, 3, 4, 5, 12],
                 names=['tx', 'chr', 'strand', 'txS', 'txE', 'gene'])
rg = rg[rg.tx.str.startswith('NM_') & rg.chr.isin(CHR)]
rg['tss'] = np.where(rg.strand == '+', rg.txS, rg.txE)
hk = pd.read_csv(R / '_data_local/ext/HRT_Atlas_Housekeeping_GenesHuman.csv', sep=';')
hk_tx = set(hk.Refseq.dropna()); hk_gene = set(hk['Gene.name'].dropna())
rg['hk'] = rg.tx.str.split('.').str[0].isin(hk_tx)
# one promoter per gene: the HRT transcript if listed, else the first NM_
rg = rg.sort_values(['gene', 'hk'], ascending=[True, False]).drop_duplicates('gene')
pr = pd.DataFrame(dict(chr=rg.chr, start=(rg.tss - 1000).clip(lower=0), end=rg.tss + 1000,
                       cls=np.where(rg.gene.isin(hk_gene), 'prom_HK', 'prom_other'), gene=rg.gene))
reg = pd.concat([el, pr], ignore_index=True).sort_values(['chr', 'start']).reset_index(drop=True)
log(f'regions: distal_active={int((reg.cls=="distal_active").sum())}  prom_HK={int((reg.cls=="prom_HK").sum())}  '
    f'prom_other={int((reg.cls=="prom_other").sum())}')

def region_sums(path):
    b = pyBigWig.open(str(path)); out = np.zeros(len(reg))
    for i, (c, s, e) in enumerate(zip(reg.chr, reg.start, reg.end)):
        iv = b.intervals(c, int(s), int(e)) or []
        out[i] = sum(v * (min(e, ie) - max(s, is_)) for is_, ie, v in iv)
    tot = b.header()['sumData']          # base-weighted sum over the whole file
    b.close(); return out, tot

# ---------------------------------------------------------------- per library
rows, S = [], {}
for assay, d in LIB.items():
    for cond, names in d.items():
        for n in names:
            s, tot = region_sums(BW / f'{n}.hg19.bw'); S[n] = s
            r = dict(assay=assay, cond=cond, lib=n, genome_total=tot)
            for c in ['distal_active', 'prom_HK', 'prom_other']:
                r[f'share_{c}'] = s[(reg.cls == c).to_numpy()].sum() / tot
            r['share_background'] = 1 - r['share_distal_active'] - r['share_prom_HK'] - r['share_prom_other']
            rows.append(r); log(f'  done {n}')
lib = pd.DataFrame(rows); lib.to_csv(OUT / 'bpm_signal_shares.tsv', sep='\t', index=False)
log('\nShare of genome-wide BPM signal by region class (per library):')
log(lib.drop(columns='lib').to_string(index=False, float_format=lambda x: f'{x:.4f}'))

# ---------------------------------------------------------------- per region class, HCMV vs UI
log('\nlog2 HCMV/UI, per region (mean of 2 reps, pseudocount 0.05 x region length in BPM units):')
per = reg.copy(); summ = []
for assay, d in LIB.items():
    L = (reg.end - reg.start).to_numpy()
    ui = np.mean([S[n] for n in d['UI']], axis=0) / L; hc = np.mean([S[n] for n in d['HCMV']], axis=0) / L
    per[f'{assay}_UI'] = ui; per[f'{assay}_HCMV'] = hc
    per[f'd{assay}'] = np.log2((hc + 0.05) / (ui + 0.05))
    shares = lib[lib.assay == assay].groupby('cond')[[c for c in lib.columns if c.startswith('share_')]].mean()
    for c in ['distal_active', 'prom_HK', 'prom_other']:
        m = (reg.cls == c).to_numpy()
        # promoters with real signal only: top half of UI signal within the class
        mm = m & (ui >= np.median(ui[m]))
        x = per.loc[mm, f'd{assay}']
        summ.append(dict(assay=assay, cls=c, n=int(mm.sum()), median_log2FC=x.median(),
                         frac_down=(x < 0).mean(), frac_down_gt1=(x < -1).mean(),
                         class_share_UI=shares.loc['UI', f'share_{c}'], class_share_HCMV=shares.loc['HCMV', f'share_{c}'],
                         log2_share_ratio=np.log2(shares.loc['HCMV', f'share_{c}'] / shares.loc['UI', f'share_{c}'])))
    bg = shares['share_background']
    summ.append(dict(assay=assay, cls='background', n=np.nan, median_log2FC=np.nan, frac_down=np.nan, frac_down_gt1=np.nan,
                     class_share_UI=bg['UI'], class_share_HCMV=bg['HCMV'], log2_share_ratio=np.log2(bg['HCMV'] / bg['UI'])))
sm = pd.DataFrame(summ); sm.to_csv(OUT / 'bpm_class_change.tsv', sep='\t', index=False)
per.to_csv(OUT / 'region_signal.tsv.gz', sep='\t', index=False)
log(sm.to_string(index=False, float_format=lambda x: f'{x:+.3f}'))
log('\nReading: median log2FC of top-half regions per class; class_share = fraction of genome-wide BPM in that class.')
log('If prom_HK falls as much as distal elements and background share rises -> global loss of enrichment (FRiP),')
log('not specific to distal landscape; if prom_HK is stable -> distal loss is not a normalisation artefact.')
