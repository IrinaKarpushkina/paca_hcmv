# Read-through downstream of gene ends from NHDF TT-seq / total RNA bigWigs (unstranded, cov_norm; hg38).
# Window: [TES, TES + min(50 kb, distance to next annotated gene in the downstream direction)], kept if >= 10 kb.
# RT = log2((down + eps) / (body + eps)); dRT = mean(RT_inf) - mean(RT_mock) over siControl-A/B.
import numpy as np, pandas as pd, pyBigWig
OUT = 'step12_hic_polymer/results/'
G = pd.read_csv(OUT + 'hg38_genes_ens110.tsv.gz', sep='\t')
pc = G[G.gene_type == 'protein_coding'].copy()
# distance to next gene (any biotype except tiny pseudogenes are kept; any strand) downstream of TES
other = G[G.gene_type.isin(['protein_coding', 'lncRNA'])]
free = []
for c, d in pc.groupby('chr'):
    o = other[other.chr == c]; s = np.sort(o.start.values); e_sorted = np.sort(o.end.values)
    for _, g in d.iterrows():
        if g.strand == '+':
            nxt = s[s > g.tes]; nxt = nxt[nxt > g.end]
            dist = (nxt[0] - g.tes) if len(nxt) else 10**7
            # also genes overlapping the window that started before TES but end after it (other than self)
            ov = o[(o.start <= g.tes) & (o.end > g.tes + 1000) & (o.gid != g.gid)]
        else:
            prv = e_sorted[e_sorted < g.tes]; prv = prv[prv < g.start]
            dist = (g.tes - prv[-1]) if len(prv) else 10**7
            ov = o[(o.end >= g.tes) & (o.start < g.tes - 1000) & (o.gid != g.gid)]
        free.append((g.gid, 0 if len(ov) else dist))
pc = pc.merge(pd.DataFrame(free, columns=['gid', 'dfree']), on='gid')
pc['wlen'] = np.minimum(pc.dfree, 50000)
pc = pc[pc.wlen >= 10000].copy()
print('genes with a clean >=10 kb downstream window:', len(pc), flush=True)

S = {'TT': ('GSE284780', {'96': ('GSM8693269_TT09', 'GSM8693270_TT10', 'GSM8693271_TT11', 'GSM8693272_TT12'),
                          '72': ('GSM8693277_TT17', 'GSM8693278_TT18', 'GSM8693279_TT19', 'GSM8693280_TT20')}),
     'tot': ('GSE284781', {'96': ('GSM8693293_TR09', 'GSM8693294_TR10', 'GSM8693295_TR11', 'GSM8693296_TR12'),
                           '72': ('GSM8693301_TR17', 'GSM8693302_TR18', 'GSM8693303_TR19', 'GSM8693304_TR20')})}
# order within each tuple: mock siCtrl-A, mock siCtrl-B, MOI5 siCtrl-A, MOI5 siCtrl-B
def stat(b, c, s, e):
    if e <= s: return np.nan
    v = b.stats(c, int(s), int(e), type='mean')[0]
    return np.nan if v is None else v
res = pc[['gid', 'chr', 'strand', 'tss', 'tes', 'wlen']].copy()
for assay, (gse, tp) in S.items():
    for t, files in tp.items():
        rts = []
        for k, f in enumerate(files):
            b = pyBigWig.open(f'_data_local/geo/{gse}/{f}_cov_norm.bw')
            body = []; down = []
            for g in pc.itertuples():
                lo, hi = min(g.tss, g.tes), max(g.tss, g.tes)
                body.append(stat(b, g.chr, lo, hi))
                if g.strand == '+': down.append(stat(b, g.chr, g.tes, min(g.tes + g.wlen, b.chroms()[g.chr])))
                else: down.append(stat(b, g.chr, max(0, g.tes - g.wlen), g.tes))
            body = np.array(body); down = np.array(down)
            eps = 0.05
            nm = f'{assay}{t}_{["mA", "mB", "iA", "iB"][k]}'
            res[nm + '_body'] = body; res[nm + '_down'] = down
            res[nm + '_RT'] = np.log2((down + eps) / (body + eps))
            print(nm, 'median body %.2f down %.2f' % (np.nanmedian(body), np.nanmedian(down)), flush=True)
        p = f'{assay}{t}'
        res[f'RT_mock_{p}'] = res[[f'{p}_mA_RT', f'{p}_mB_RT']].mean(1)
        res[f'dRT_{p}'] = res[[f'{p}_iA_RT', f'{p}_iB_RT']].mean(1) - res[f'RT_mock_{p}']
        res[f'ldown_{p}'] = np.log2((res[[f'{p}_iA_down', f'{p}_iB_down']].mean(1) + 0.05) / (res[[f'{p}_mA_down', f'{p}_mB_down']].mean(1) + 0.05))
        res[f'lbody_{p}'] = np.log2((res[[f'{p}_iA_body', f'{p}_iB_body']].mean(1) + 0.05) / (res[[f'{p}_mA_body', f'{p}_mB_body']].mean(1) + 0.05))
res.to_csv(OUT + 'readthrough_genes.tsv.gz', sep='\t', index=False)
expr = res[[c for c in res if c.endswith('_body') and c.startswith('TT')]].min(1) > 0.5
for p in ['TT72', 'TT96', 'tot72', 'tot96']:
    d = res[expr]
    print(p, 'expressed genes', len(d), 'median RT mock %.2f, median dRT %+.3f (IQR %.2f..%.2f), frac dRT>0 %.2f; median log2 down inf/mock %+.2f, body %+.2f' % (
        d[f'RT_mock_{p}'].median(), d[f'dRT_{p}'].median(), d[f'dRT_{p}'].quantile(.25), d[f'dRT_{p}'].quantile(.75),
        (d[f'dRT_{p}'] > 0).mean(), d[f'ldown_{p}'].median(), d[f'lbody_{p}'].median()))
