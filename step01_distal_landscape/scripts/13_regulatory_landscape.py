"""Step 1: baseline (UI, HS68 48 h) distal regulatory landscape of expressed genes.

Distal elements = merged UI ATAC peaks, minus ENCODE hg19 blacklist, minus +/-2.5 kb of any
annotated TSS (promoters are handled separately by a colleague and are not analysed here).
Active = overlaps a UI H3K27ac peak. Annotated with UI TEAD1 and CTCF peaks and pooled BigWig signals.
Element->gene links: (A) UI H3K27ac HiChIP loops (10 kb bins, one anchor on a TSS bin of the gene,
other anchor on the element); (B) sensitivity set: all active distal elements within 100 kb of the gene TSS.
ABC-like weight = activity x contact, normalised within gene; activity = sqrt(ATAC x H3K27ac).
Interval arithmetic is bedtools-equivalent (merge / intersect / window) implemented with numpy.
"""
from pathlib import Path
import gzip, io, json, requests
import numpy as np, pandas as pd, pyBigWig
from hcmv.paths import PAPER_DATA, PAPER_TABLES, step_results

G = PAPER_DATA / 'geo'
OUT = step_results(1); OUT.mkdir(exist_ok=True)
CHR = [f'chr{i}' for i in range(1, 23)] + ['chrX']
BIN, PROM, WIN, TPM_MIN, Q_MAX = 10_000, 2_500, 100_000, 0.5, 0.01
stats = {}

def bed(path, cols=3):
    d = pd.read_csv(path, sep='\t', header=None, usecols=range(cols)).iloc[:, :3]
    d.columns = ['chr', 'start', 'end']
    return d[d.chr.isin(CHR)]

def merge(d):
    out = []
    for c, x in d.sort_values(['chr', 'start']).groupby('chr', sort=False):
        s, e = x.start.values, x.end.values
        emax = np.maximum.accumulate(e)
        new = np.r_[True, s[1:] > emax[:-1]]
        grp = np.cumsum(new) - 1
        out.append(pd.DataFrame({'chr': c, 'start': s[new], 'end': pd.Series(emax).groupby(grp).max().values}))
    return pd.concat(out, ignore_index=True)

def overlaps(a, b):
    """bool per row of a: overlaps any interval of merged b"""
    res = np.zeros(len(a), bool)
    for c, idx in a.groupby('chr').groups.items():
        bb = b[b.chr == c]
        if bb.empty: continue
        bs, be = bb.start.values, bb.end.values
        x = a.loc[idx]
        j = np.searchsorted(bs, x.end.values, 'left') - 1
        res[a.index.get_indexer(idx)] = (j >= 0) & (be[np.clip(j, 0, None)] > x.start.values)
    return res

# ---- genes, TSS, expression
gtf = pd.read_csv(PAPER_DATA / 'gencode.v19.annotation.gtf.gz', sep='\t', comment='#', header=None,
                  usecols=[0, 2, 3, 4, 6, 8], names=['chr', 'f', 's', 'e', 'strand', 'a'])
gtf = gtf[gtf.f.isin(['gene', 'transcript']) & gtf.chr.isin(CHR)]
gtf['gene_id'] = gtf.a.str.extract(r'gene_id "([^"]+)"')[0]
gtf['gene_type'] = gtf.a.str.extract(r'gene_type "([^"]+)"')[0]
gtf['gene_name'] = gtf.a.str.extract(r'gene_name "([^"]+)"')[0]
gtf['tss'] = np.where(gtf.strand == '+', gtf.s - 1, gtf.e - 1)
tx = gtf[gtf.f == 'transcript'][['chr', 'tss', 'gene_id']].drop_duplicates()
genes = gtf[gtf.f == 'gene'][['gene_id', 'gene_name', 'gene_type', 'chr', 'strand', 'tss']].rename(columns={'tss': 'gene_tss'})
tpm = pd.read_csv(PAPER_TABLES / 'gene_TPM_from_Salmon.tsv.gz', sep='\t')
tpm['TPM_UI'] = tpm[['UI_rep1', 'UI_rep2']].mean(1); tpm['TPM_HCMV'] = tpm[['HCMV_rep1', 'HCMV_rep2']].mean(1)
genes = genes.merge(tpm[['gene_id', 'TPM_UI', 'TPM_HCMV']], on='gene_id', how='left').fillna({'TPM_UI': 0, 'TPM_HCMV': 0})
genes['expressed_UI'] = genes.TPM_UI >= TPM_MIN
stats['genes_total'] = len(genes); stats['genes_expressed_UI'] = int(genes.expressed_UI.sum())

# ---- elements
bl_path = PAPER_DATA / 'hg19-blacklist.v2.bed.gz'
if not bl_path.exists():
    r = requests.get('https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg19-blacklist.v2.bed.gz', timeout=120)
    r.raise_for_status(); bl_path.write_bytes(r.content)
bl = merge(bed(bl_path))
atac = merge(bed(G/'GSE254734_ATAC_HS68_UI.conservative_overlap.hg19.narrowPeak.gz'))
stats['atac_merged'] = len(atac)
atac = atac[~overlaps(atac, bl)].reset_index(drop=True); stats['atac_no_blacklist'] = len(atac)
mid = ((atac.start + atac.end) // 2).values
dmin = np.full(len(atac), np.inf)
for c, idx in atac.groupby('chr').groups.items():
    t = np.sort(tx[tx.chr == c].tss.values); i = atac.index.get_indexer(idx)
    j = np.clip(np.searchsorted(t, mid[i]), 1, len(t) - 1)
    near = np.minimum(np.abs(t[j] - mid[i]), np.abs(t[j - 1] - mid[i]))
    ov = overlaps(atac.loc[idx], pd.DataFrame({'chr': c, 'start': t - PROM, 'end': t + PROM + 1}))
    dmin[i] = np.where(ov, 0, near)
atac['dist_nearest_TSS'] = dmin
el = atac[atac.dist_nearest_TSS > 0].reset_index(drop=True); stats['distal_elements'] = len(el)
for name, f in [('H3K27ac', 'GSE254736_H3K27ac_ChIP_HS68_UI'), ('TEAD1', 'GSE254736_TEAD1_ChIP_HS68_UI'), ('CTCF', 'GSE254736_CTCF_ChIP_HS68_UI')]:
    el[f'{name}_peak'] = overlaps(el, merge(bed(G/f'{f}.conservative_overlap.hg19.narrowPeak.gz')))
el['active'] = el.H3K27ac_peak
for name, f, flank in [('ATAC', 'GSE254734_ATAC_HS68_UI', 0), ('H3K27ac', 'GSE254736_H3K27ac_ChIP_HS68_UI', 1000),
                       ('TEAD1', 'GSE254736_TEAD1_ChIP_HS68_UI', 0), ('CTCF', 'GSE254736_CTCF_ChIP_HS68_UI', 0)]:
    bw = pyBigWig.open(str(G/f'{f}.pooled.hg19.bw')); L = bw.chroms()
    el[f'{name}_signal'] = [ (bw.stats(c, max(0, s - flank), min(L[c], e + flank), type='mean')[0] or 0.0)
                             for c, s, e in zip(el.chr, el.start, el.end)]
    bw.close()
el['activity'] = np.sqrt(el.ATAC_signal * el.H3K27ac_signal)
el['element_id'] = el.chr + ':' + el.start.astype(str) + '-' + el.end.astype(str)
stats['active_distal'] = int(el.active.sum()); stats['active_distal_TEAD1'] = int((el.active & el.TEAD1_peak).sum())

# ---- links A: HiChIP UI loops
lp = pd.read_csv(G/'GSE254737_H3K27ac_HiChIP_HS68_UI_pooled.hg19.loops.tsv.gz', sep='\t')
stats['loops_total'] = len(lp); lp = lp[(lp['Q-Value_Bias'] < Q_MAX) & (lp.chr1 == lp.chr2) & lp.chr1.isin(CHR)]
stats['loops_q<0.01_cis'] = len(lp)
lp = pd.concat([pd.DataFrame({'chr': lp.chr1, 'bA': lp.s1 // BIN, 'bB': lp.s2 // BIN, 'cc': lp.cc}),
                pd.DataFrame({'chr': lp.chr1, 'bA': lp.s2 // BIN, 'bB': lp.s1 // BIN, 'cc': lp.cc})])
tb = tx.assign(bA=tx.tss // BIN)[['chr', 'bA', 'gene_id']].drop_duplicates()
act = el[el.active].copy()
eb = pd.concat([act.assign(bB=act.start // BIN), act.assign(bB=(act.end - 1) // BIN)])[['chr', 'bB', 'element_id']].drop_duplicates()
la = lp.merge(tb, on=['chr', 'bA']).merge(eb, on=['chr', 'bB'])
la = la.groupby(['gene_id', 'element_id'], as_index=False).cc.max().assign(link='HiChIP')
# ---- links B: 100 kb window around gene TSS (expressed genes)
ge = genes[genes.expressed_UI]; rows = []
for c, gg in ge.groupby('chr'):
    a = act[act.chr == c]; m = ((a.start + a.end) // 2).values; o = np.argsort(m); m = m[o]; ids = a.element_id.values[o]
    for gid, t in zip(gg.gene_id, gg.gene_tss):
        i0, i1 = np.searchsorted(m, t - WIN), np.searchsorted(m, t + WIN)
        rows += [(gid, e) for e in ids[i0:i1]]
lb = pd.DataFrame(rows, columns=['gene_id', 'element_id']).assign(link='window100kb')
links = pd.concat([la, lb], ignore_index=True)
links = links.merge(el[['element_id', 'chr', 'start', 'end', 'TEAD1_peak', 'CTCF_peak', 'activity', 'TEAD1_signal']], on='element_id')
links = links.merge(genes[['gene_id', 'gene_name', 'gene_tss', 'expressed_UI']], on='gene_id')
links['distance'] = ((links.start + links.end) // 2 - links.gene_tss).abs()
links['contact'] = np.where(links.link == 'HiChIP', links.cc, 1.0 / np.maximum(links.distance, 5000) * 5000)
links['abc_score'] = links.activity * links.contact
links['abc_fraction'] = links.abc_score / links.groupby(['gene_id', 'link']).abc_score.transform('sum')
links = links[links.expressed_UI].drop(columns=['expressed_UI'])
stats['links_HiChIP_expressed'] = int((links.link == 'HiChIP').sum()); stats['links_window_expressed'] = int((links.link == 'window100kb').sum())

# ---- gene-level landscape
def summarise(d, tag):
    g = d.groupby('gene_id')
    s = pd.DataFrame({f'n_distal_{tag}': g.size(),
                      f'n_TEAD1_{tag}': g.TEAD1_peak.sum(),
                      f'act_TEAD1_{tag}': d[d.TEAD1_peak].groupby('gene_id').activity.sum(),
                      f'act_nonTEAD1_{tag}': d[~d.TEAD1_peak].groupby('gene_id').activity.sum(),
                      f'abc_TEAD1_share_{tag}': d[d.TEAD1_peak].groupby('gene_id').abc_fraction.sum()}).fillna(0)
    s[f'n_nonTEAD1_{tag}'] = s[f'n_distal_{tag}'] - s[f'n_TEAD1_{tag}']
    return s
gl = genes[genes.expressed_UI].set_index('gene_id')
gl = gl.join(summarise(links[links.link == 'HiChIP'], 'HiChIP')).join(summarise(links[links.link == 'window100kb'], 'win'))
gl = gl.fillna({c: 0 for c in gl.columns if c.startswith(('n_', 'act_', 'abc_'))})
gl['TEAD1_distal_gene'] = gl.n_TEAD1_HiChIP > 0
gl['TEAD1_distal_gene_win'] = gl.n_TEAD1_win > 0
stats['genes_with_HiChIP_distal'] = int((gl.n_distal_HiChIP > 0).sum())
stats['TEAD1_distal_genes_HiChIP'] = int(gl.TEAD1_distal_gene.sum())
stats['TEAD1_distal_genes_window'] = int(gl.TEAD1_distal_gene_win.sum())
t = gl[gl.TEAD1_distal_gene]
stats['TEAD1_genes_median_nonTEAD1_elements'] = float(t.n_nonTEAD1_HiChIP.median())
stats['TEAD1_genes_frac_with_>=1_nonTEAD1'] = round(float((t.n_nonTEAD1_HiChIP > 0).mean()), 3)
stats['TEAD1_genes_median_ABC_TEAD1_share'] = round(float(t.abc_TEAD1_share_HiChIP.median()), 3)
ov = gl[gl.TEAD1_distal_gene | gl.TEAD1_distal_gene_win]
stats['TEAD1_gene_overlap_HiChIP_vs_window_jaccard'] = round(float((gl.TEAD1_distal_gene & gl.TEAD1_distal_gene_win).sum() / len(ov)), 3)

el.to_csv(OUT/'distal_elements_UI.tsv.gz', sep='\t', index=False)
links.drop(columns=['gene_tss']).to_csv(OUT/'element_gene_links.tsv.gz', sep='\t', index=False)
gl.reset_index().to_csv(OUT/'gene_landscape.tsv.gz', sep='\t', index=False)
(OUT/'step1_stats.json').write_text(json.dumps(stats, indent=1))
print(json.dumps(stats, indent=1))
