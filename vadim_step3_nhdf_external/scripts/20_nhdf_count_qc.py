#!/usr/bin/env python3
"""Step 20 — NHDF (GSE284780 TT-seq / GSE284781 total RNA) count QC.

Purpose (midterm, items 3 and 5): confirm the external NHDF data exist as
expected and that the planned analysis runs on them.

  1. Get the 24 siControl HTSeq gene-count files (12 TT + 12 total).
  2. Build count matrices, drop HTSeq summary rows, check IDs.
  3. Library sizes, assigned fraction, detected genes.
  4. PCA on log-CPM separately per fraction (+ joint PCA).
  5. Naive paired log2FC infected/mock per siControl×Rep block
     (NOT DESeq2; preliminary), TT vs total agreement.
  6. Optional: correlation of NHDF 96 h total-RNA log2FC with HS68 48 h
     (supp11) if the table is found.

Outputs -> $P/step20_nhdf_qc/
"""
import gzip, io, os, re, sys, tarfile, urllib.request, glob, json
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(os.environ.get('PROJ', '/l/users/vadim.gvozdev/molecularka_reproduction_20260922'))
RAW = P / 'data' / 'geo' / 'nhdf'
OUT = P / 'step20_nhdf_qc'
RAW.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

LOG = []
def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)

# ---------------------------------------------------------------- sample sheet
# From docs/HCMV-external-data-audit.md, section 3 (siControl only).
rows = [
    (96, 'mock',     'A', 1, 'GSM8693261', 'GSM8693285'),
    (96, 'mock',     'B', 1, 'GSM8693262', 'GSM8693286'),
    (96, 'infected', 'A', 1, 'GSM8693263', 'GSM8693287'),
    (96, 'infected', 'B', 1, 'GSM8693264', 'GSM8693288'),
    (96, 'mock',     'A', 2, 'GSM8693269', 'GSM8693293'),
    (96, 'mock',     'B', 2, 'GSM8693270', 'GSM8693294'),
    (96, 'infected', 'A', 2, 'GSM8693271', 'GSM8693295'),
    (96, 'infected', 'B', 2, 'GSM8693272', 'GSM8693296'),
    (72, 'mock',     'A', 1, 'GSM8693277', 'GSM8693301'),
    (72, 'mock',     'B', 1, 'GSM8693278', 'GSM8693302'),
    (72, 'infected', 'A', 1, 'GSM8693279', 'GSM8693303'),
    (72, 'infected', 'B', 1, 'GSM8693280', 'GSM8693304'),
]
pairs = pd.DataFrame(rows, columns=['time', 'cond', 'sicontrol', 'rep', 'gsm_TT', 'gsm_total'])
sheet = []
for _, r in pairs.iterrows():
    block = f"{r.time}h_si{r.sicontrol}_rep{r.rep}"
    for frac in ('TT', 'total'):
        gsm = r[f'gsm_{frac}']
        sheet.append(dict(gsm=gsm, fraction=frac, time=r.time, cond=r.cond,
                          sicontrol=r.sicontrol, rep=r.rep, block=block,
                          pair_id=f"{block}_{r.cond}",
                          sample=f"{frac}_{r.time}h_{r.cond}_{r.sicontrol}{r.rep}"))
sheet = pd.DataFrame(sheet)
sheet.to_csv(OUT / 'sample_sheet.tsv', sep='\t', index=False)
log(f'sample sheet: {len(sheet)} libraries ({(sheet.fraction=="TT").sum()} TT, {(sheet.fraction=="total").sum()} total)')

# ---------------------------------------------------------------- get files
def find_local(gsm):
    hits = sorted(RAW.glob(f'{gsm}_*gene_counts*'))
    return hits[0] if hits else None

missing = [g for g in sheet.gsm if find_local(g) is None]
if missing:
    log(f'{len(missing)} count files missing locally -> trying GEO RAW tar')
    for gse in ('GSE284780', 'GSE284781'):
        need = [g for g in missing if find_local(g) is None]
        if not need:
            break
        tar_path = RAW / f'{gse}_RAW.tar'
        if not tar_path.exists():
            url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/{gse}/suppl/{gse}_RAW.tar'
            log('download', url)
            try:
                urllib.request.urlretrieve(url, tar_path.with_suffix('.tar.part'))
                tar_path.with_suffix('.tar.part').rename(tar_path)
            except Exception as e:
                log(f'DOWNLOAD FAILED ({gse}): {e!r}')
                continue
        with tarfile.open(tar_path) as tf:
            members = [m for m in tf.getmembers()
                       if 'gene_counts' in m.name and any(m.name.startswith(g + '_') for g in need)]
            for m in members:
                tf.extract(m, RAW)
            log(f'{gse}: extracted {len(members)} gene_counts files')
    missing = [g for g in sheet.gsm if find_local(g) is None]
    if missing:
        log('STILL MISSING:', missing)
        log('If compute nodes have no internet: put the *_gene_counts.txt.gz files into', RAW)
        (OUT / 'report.txt').write_text('\n'.join(LOG) + '\n')
        sys.exit(2)

sheet['file'] = [find_local(g).name for g in sheet.gsm]

# ---------------------------------------------------------------- read counts
def read_htseq(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as fh:
        df = pd.read_csv(fh, sep='\t', header=None, comment=None)
    if df.shape[1] == 3:
        df.columns = ['gene_id', 'symbol', 'count']
    elif df.shape[1] == 2:
        df.columns = ['gene_id', 'count']
        df['symbol'] = np.nan
    else:
        raise ValueError(f'{path}: unexpected {df.shape[1]} columns')
    return df

counts, special, annot = {}, {}, None
for _, s in sheet.iterrows():
    df = read_htseq(RAW / s.file)
    is_sp = df.gene_id.astype(str).str.startswith('__')
    special[s['sample']] = df.loc[is_sp].set_index('gene_id')['count']
    g = df.loc[~is_sp].copy()
    if g.gene_id.duplicated().any():
        log(f'WARN {s["sample"]}: {g.gene_id.duplicated().sum()} duplicated gene_id')
    counts[s['sample']] = g.set_index('gene_id')['count']
    if annot is None:
        annot = g.set_index('gene_id')[['symbol']]

C = pd.DataFrame(counts).fillna(0).astype(np.int64)
n_ids = C.shape[0]
human = C.index.str.match(r'^ENSG\d+')
log(f'genes: {n_ids}; ENSG ids: {human.sum()}; non-ENSG: {(~human).sum()} '
    f'(examples: {list(C.index[~human][:5])})')
annot = annot.reindex(C.index)
annot['gene_id_nover'] = annot.index.str.replace(r'\.\d+$', '', regex=True)
dup_nover = annot.gene_id_nover.duplicated(keep=False)
log(f'Ensembl IDs ambiguous after stripping version: {dup_nover.sum()}')

# HCMV genes come as 'gene-XXX' (non-ENSG). Keep them out of host normalisation.
VIR = C.loc[~human]
log(f'viral (non-ENSG) features: {VIR.shape[0]}; examples {list(VIR.index[:4])}')
C_all = C
C = C.loc[human]

SP = pd.DataFrame(special).fillna(0)
SP.to_csv(OUT / 'htseq_special_rows.tsv', sep='\t')

for frac in ('TT', 'total'):
    cols = sheet.loc[sheet.fraction == frac, 'sample']
    out = C_all[cols].copy()
    out.insert(0, 'symbol', annot.symbol)
    out.to_csv(OUT / f'counts_{frac}.tsv.gz', sep='\t', compression='gzip')

# ---------------------------------------------------------------- library QC
lib = sheet.set_index('sample')[['fraction', 'time', 'cond', 'sicontrol', 'rep', 'gsm']].copy()
lib['assigned'] = C.sum(axis=0)                       # host (ENSG) reads
lib['viral'] = VIR.sum(axis=0).reindex(lib.index)
lib['viral_frac'] = lib.viral / (lib.viral + lib.assigned)
lib['htseq_special'] = SP.sum(axis=0).reindex(lib.index).fillna(0) if len(SP) else 0
lib['assigned_frac'] = (lib.assigned + lib.viral) / (lib.assigned + lib.viral + lib.htseq_special)
lib['detected_genes_ge10'] = (C >= 10).sum(axis=0)
for k in ('__no_feature', '__ambiguous', '__too_low_aQual', '__not_aligned', '__alignment_not_unique'):
    if k in SP.index:
        lib[k.strip('_')] = SP.loc[k].reindex(lib.index)
lib.to_csv(OUT / 'library_qc.tsv', sep='\t')
log('\nlibrary QC (host = ENSG reads, M; viral_frac = HCMV / (HCMV + host)):')
log(lib.assign(host_M=(lib.assigned / 1e6).round(2),
               viral_frac=lib.viral_frac.round(3))[['fraction', 'time', 'cond', 'sicontrol', 'rep',
                                                    'host_M', 'viral_frac', 'detected_genes_ge10']]
    .to_string())

# ---------------------------------------------------------------- log-CPM + PCA
def logcpm(M):
    lib_size = M.sum(axis=0)
    return np.log2((M + 0.5).div(lib_size + 1.0, axis=1) * 1e6)

def log_mr(M):
    """DESeq2-style median-of-ratios size factors on host genes, then log2(count/sf + 0.5)."""
    pos = M[(M > 0).all(axis=1)]
    lg = np.log(pos)
    sf = np.exp((lg.sub(lg.mean(axis=1), axis=0)).median(axis=0))
    return np.log2(M.div(sf, axis=1) + 0.5), sf

def keep_expressed(M, min_cpm=1.0, min_n=None):
    cpm = M.div(M.sum(axis=0), axis=1) * 1e6
    min_n = min_n or max(2, M.shape[1] // 3)
    return (cpm >= min_cpm).sum(axis=1) >= min_n

def pca(L, n=4):
    X = L.sub(L.mean(axis=1), axis=0).T.values
    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    var = S ** 2 / (S ** 2).sum()
    pcs = pd.DataFrame(U[:, :n] * S[:n], index=L.columns, columns=[f'PC{i+1}' for i in range(n)])
    return pcs, var[:n]

pca_res = {}
for name, cols in [('TT', sheet['sample'][sheet.fraction == 'TT']),
                   ('total', sheet['sample'][sheet.fraction == 'total']),
                   ('joint', sheet['sample'])]:
    M = C[cols]
    keep = keep_expressed(M)
    L = logcpm(M.loc[keep])
    top = L.var(axis=1).sort_values(ascending=False).index[:2000]
    pcs, var = pca(L.loc[top])
    pcs = pcs.join(lib[['fraction', 'time', 'cond', 'sicontrol', 'rep']])
    pcs.to_csv(OUT / f'pca_{name}.tsv', sep='\t')
    pca_res[name] = (pcs, var)
    log(f'\nPCA {name}: genes kept {keep.sum()}, top-2000 var; variance explained '
        + ', '.join(f'PC{i+1}={v:.1%}' for i, v in enumerate(var)))
    # which factor separates PC1/PC2?
    for pc in ('PC1', 'PC2'):
        eta = {}
        for f in ('fraction', 'time', 'cond', 'sicontrol', 'rep'):
            g = pcs.groupby(f)[pc]
            if g.ngroups < 2:
                continue
            ss_b = sum(len(v) * (v.mean() - pcs[pc].mean()) ** 2 for _, v in g)
            ss_t = ((pcs[pc] - pcs[pc].mean()) ** 2).sum()
            eta[f] = round(float(ss_b / ss_t), 2)
        log(f'  {pc} eta^2 by factor: {eta}')

# ---------------------------------------------------------------- naive paired log2FC
# For each fraction × time: within each siControl×Rep block, infected − mock
# on median-of-ratios normalised log2 counts; average over blocks. Preliminary, not a replacement for DESeq2/limma.
lfc = {}
for frac in ('TT', 'total'):
    for t in (72, 96):
        s = sheet[(sheet.fraction == frac) & (sheet.time == t)]
        M = C[s['sample']]
        keep = keep_expressed(M, min_n=max(2, len(s) // 2))
        L, sf = log_mr(M.loc[keep])
        log(f'{frac} {t}h size factors: ' + ', '.join(f'{k.split("_",2)[2]}={v:.2f}' for k, v in sf.items()))
        diffs = []
        for blk, g in s.groupby('block'):
            inf = g.loc[g.cond == 'infected', 'sample'].iloc[0]
            mock = g.loc[g.cond == 'mock', 'sample'].iloc[0]
            diffs.append(L[inf] - L[mock])
        D = pd.concat(diffs, axis=1)
        lfc[f'{frac}_{t}h'] = D.mean(axis=1)
        if D.shape[1] > 1:
            r = D.corr(method='spearman').values[np.triu_indices(D.shape[1], 1)]
            log(f'{frac} {t}h: {D.shape[1]} blocks, genes {keep.sum()}, '
                f'between-block Spearman of log2FC: {np.round(r, 2).tolist()}')
LFC = pd.DataFrame(lfc)
LFC.insert(0, 'symbol', annot.symbol.reindex(LFC.index))
LFC.insert(1, 'gene_id_nover', annot.gene_id_nover.reindex(LFC.index))
LFC.to_csv(OUT / 'naive_paired_log2fc.tsv.gz', sep='\t', compression='gzip')

log('median naive log2FC: ' + str(LFC.drop(columns=['symbol', 'gene_id_nover']).median().round(2).to_dict()))
log('\nSpearman between naive log2FC vectors (pairwise complete):')
log(LFC.drop(columns=['symbol', 'gene_id_nover']).corr(method='spearman').round(2).to_string())

# ---------------------------------------------------------------- HS68 comparison
# eLife 101578 Supplementary file 11 (DESeq2, betaPrior=TRUE -> shrunk LFC, HS68 48 h hpi).
# Sheets: DEG (padj<0.01 & |LFC|>1), Insignificant, Low Count; 'DEG CMV' duplicates DEG.
HS_URL = 'https://cdn.elifesciences.org/articles/101578/elife-101578-supp11-v1.xlsx'
def get_supp11():
    env = os.environ.get('HS68_SUPP11')
    if env and Path(env).exists():
        return Path(env)
    for base in (P / 'data', P / 'tables', RAW.parent):
        hits = sorted(base.glob('**/elife-101578-supp11*.xlsx'))
        if hits:
            return hits[0]
    dst = RAW.parent / 'elife-101578-supp11-v1.xlsx'
    try:
        log('download', HS_URL)
        urllib.request.urlretrieve(HS_URL, dst)
        return dst
    except Exception as e:
        log(f'HS68 supp11 download failed: {e!r}')
        return None

J = None
f11 = get_supp11()
if f11 is not None:
    xl = pd.ExcelFile(f11)
    parts = [xl.parse(sh) for sh in ('DEG', 'Insignificant', 'Low Count') if sh in xl.sheet_names]
    hs = pd.concat(parts, ignore_index=True)
    hs['key'] = hs['Geneid'].astype(str).str.replace(r'\.\d+$', '', regex=True)
    hs = hs.drop_duplicates('key').set_index('key')
    log(f'\nHS68 supp11: {len(hs)} genes; classes {hs.classification.value_counts().to_dict()}')
    nh = LFC.set_index('gene_id_nover').drop(columns=['symbol'])
    J = nh.join(hs[['gene_name', 'log2FoldChange', 'padj', 'classification']]
                .rename(columns={'log2FoldChange': 'HS68_48h'}), how='inner')
    J.to_csv(OUT / 'nhdf_vs_hs68_log2fc.tsv.gz', sep='\t', compression='gzip')
    tested = J.classification.isin(['DEG', 'Insignificant'])
    cols = ['TT_72h', 'TT_96h', 'total_72h', 'total_96h']
    rows = []
    for c in cols:
        m = tested & J[c].notna()
        rho_all = J.loc[m, [c, 'HS68_48h']].corr(method='spearman').iloc[0, 1]
        d = m & (J.classification == 'DEG')
        sign = (np.sign(J.loc[d, c]) == np.sign(J.loc[d, 'HS68_48h'])).mean()
        dn = d & (J.HS68_48h < 0); up = d & (J.HS68_48h > 0)
        rows.append(dict(nhdf=c, n_shared=int(m.sum()), spearman_all=round(rho_all, 3),
                         n_HS68_DEG=int(d.sum()), sign_agree_DEG=round(sign, 3),
                         down_DEG_agree=round((J.loc[dn, c] < 0).mean(), 3),
                         up_DEG_agree=round((J.loc[up, c] > 0).mean(), 3)))
    CMP = pd.DataFrame(rows)
    CMP.to_csv(OUT / 'nhdf_vs_hs68_summary.tsv', sep='\t', index=False)
    log('NHDF naive log2FC vs HS68 48 h (tested genes = DEG + Insignificant):')
    log(CMP.to_string(index=False))
else:
    log('HS68 table unavailable -> skip cross-study comparison')

# ---------------------------------------------------------------- figures
try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    colors = {'mock': '#4C78A8', 'infected': '#E45756'}
    markers = {72: 'o', 96: 's'}
    for ax, name in zip(axes, ('TT', 'total', 'joint')):
        pcs, var = pca_res[name]
        for _, r in pcs.iterrows():
            ax.scatter(r.PC1, r.PC2, c=colors[r.cond], marker=markers[r.time], s=70,
                       edgecolor='k' if r.fraction == 'TT' else 'none', linewidth=1)
        ax.set_title(f'{name}')
        ax.set_xlabel(f'PC1 ({var[0]:.0%})'); ax.set_ylabel(f'PC2 ({var[1]:.0%})')
    from matplotlib.lines import Line2D
    h = [Line2D([], [], ls='', marker='o', c=colors['mock'], label='mock'),
         Line2D([], [], ls='', marker='o', c=colors['infected'], label='infected'),
         Line2D([], [], ls='', marker='o', c='grey', label='72 h'),
         Line2D([], [], ls='', marker='s', c='grey', label='96 h'),
         Line2D([], [], ls='', marker='o', mfc='white', mec='k', label='TT (joint)')]
    axes[2].legend(handles=h, fontsize=8, loc='best')
    fig.suptitle('NHDF siControl libraries: PCA on log-CPM (top 2000 variable genes)')
    fig.tight_layout(); fig.savefig(OUT / 'fig_nhdf_pca.png', dpi=200); plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    lib_plot = lib.sort_values(['fraction', 'time', 'cond'])
    ax[0].bar(range(len(lib_plot)), lib_plot.assigned / 1e6,
              color=[colors[c] for c in lib_plot.cond])
    ax[0].set_xticks(range(len(lib_plot)))
    ax[0].set_xticklabels(lib_plot.index, rotation=90, fontsize=6)
    ax[0].set_ylabel('host (ENSG) reads, M')
    ax[2].bar(range(len(lib_plot)), lib_plot.viral_frac, color=[colors[c] for c in lib_plot.cond])
    ax[2].set_xticks(range(len(lib_plot)))
    ax[2].set_xticklabels(lib_plot.index, rotation=90, fontsize=6)
    ax[2].set_ylabel('HCMV read fraction')
    x, y = LFC['total_96h'], LFC['TT_96h']
    m = x.notna() & y.notna()
    ax[1].scatter(x[m], y[m], s=2, alpha=0.3, c='k')
    ax[1].set_xlabel('total RNA log2FC inf/mock (96 h, naive)')
    ax[1].set_ylabel('TT-seq log2FC inf/mock (96 h, naive)')
    ax[1].axhline(0, lw=.5); ax[1].axvline(0, lw=.5)
    fig.tight_layout(); fig.savefig(OUT / 'fig_nhdf_libs_tt_vs_total.png', dpi=200); plt.close(fig)

    if J is not None:
        fig, ax = plt.subplots(figsize=(4.8, 4.6))
        m = J.total_96h.notna() & J.HS68_48h.notna() & J.classification.isin(['DEG', 'Insignificant'])
        deg = J.classification == 'DEG'
        ax.scatter(J.HS68_48h[m & ~deg], J.total_96h[m & ~deg], s=2, alpha=0.25, c='0.6', label='HS68 not DEG')
        ax.scatter(J.HS68_48h[m & deg], J.total_96h[m & deg], s=3, alpha=0.5, c='#E45756', label='HS68 DEG')
        ax.legend(fontsize=7, markerscale=4)
        rho = J.loc[m, ['HS68_48h', 'total_96h']].corr(method='spearman').iloc[0, 1]
        ax.set_xlabel('HS68 48 h log2FC (supp11)'); ax.set_ylabel('NHDF 96 h total RNA log2FC (naive)')
        ax.set_title(f'Spearman rho = {rho:.2f}, n = {m.sum()}')
        ax.axhline(0, lw=.5); ax.axvline(0, lw=.5)
        fig.tight_layout(); fig.savefig(OUT / 'fig_hs68_vs_nhdf96.png', dpi=200); plt.close(fig)
    log('\nfigures written')
except Exception as e:
    log(f'figures skipped: {e!r}')

(OUT / 'report.txt').write_text('\n'.join(LOG) + '\n')
log('done ->', OUT)
