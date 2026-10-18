#!/usr/bin/env python3
"""Step 25 — test and visualise the TEAD-independent loss of a TWIST/E-box enhancer program (H1.8, V1).

Run from the repository root, stage by stage (each stage caches its output):
    python3 vadim_step5_ebox_program/scripts/25_ebox_program.py motifs|models|genes|profiles|tracks
Local data (not in git; _data_local/ is excluded): _data_local/bw/*.bw (GSE254741 HS68 bigWigs),
_data_local/bw/hg19.2bit, _data_local/bw/refGene.txt.gz. Motif matrices: scripts/motifs/*.motif (HOMER).

Tests (see vadim_step4_nontead1_elements/README.md):
  T2 independence — element dAct ~ motif presence (TWIST, TCF4, TEAD, AP-1, CEBP) + local/hub TEAD1 loss
     + GC/CpG + baseline signals; separately for non-TEAD1 and TEAD1 elements.
  T3 gene level — share of a gene's HiChIP input from non-TEAD1 TWIST/E-box elements predicts dRNA at
     equal TEAD1 loss (HS68), and the same in NHDF (transfer).
  T4a cascade — is there TEAD1 loss at the TWIST1/2, PRRX1, TCF4, CEBPD loci themselves?
  Visual — average H3K27ac/ATAC profiles for motif-defined groups (not outcome-defined), and genome tracks.
"""
import sys, gzip, json
from pathlib import Path
import numpy as np
import pandas as pd

R = Path('.').resolve()
S4 = R / 'vadim_step4_nontead1_elements' / 'results'
S5 = R / 'vadim_step5_ebox_program'
OUT = S5 / 'results'; OUT.mkdir(parents=True, exist_ok=True)
BW = R / '_data_local' / 'bw'
CACHE = R / '_data_local' / 'cache'; CACHE.mkdir(parents=True, exist_ok=True)
MOT = S5 / 'scripts' / 'motifs'
MOTIFS = ['TWIST', 'TCF4', 'TEAD', 'TEAD1', 'AP1', 'FRA1', 'CEBP', 'ATF3']
stage = sys.argv[1] if len(sys.argv) > 1 else 'motifs'

def log(*a, fn=None):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    if fn:
        with open(OUT / fn, 'a') as fh: fh.write(s + '\n')

def elements():
    X = pd.read_csv(S4 / 'elements_annotated.tsv.gz', sep='\t')
    N = pd.read_csv(S4 / 'nonTEAD1_elements_GC.tsv.gz', sep='\t')[['element_id', 'near_dist', 'near_dT']]
    X = X.merge(N, on='element_id', how='left')
    X['mid'] = (X.start + X.end) // 2
    return X

# ------------------------------------------------------------------ stage: motifs
def read_motif(fn):
    lines = open(fn).read().strip().split('\n')
    thr = float(lines[0].split('\t')[2])
    P = np.array([[float(v) for v in l.split()] for l in lines[1:]])
    P = P / P.sum(1, keepdims=True)
    return np.log(np.maximum(P, 1e-3) / 0.25), thr

def scan(codes, LO, thr):
    # codes: (n, L) uint8 in 0..4 (4 = N); LO: (w, 4) log-odds; returns max score over both strands >= thr
    w = LO.shape[0]; L = codes.shape[1]
    LOx = np.vstack([LO.T, np.full((1, w), -10.0)])           # (5, w)
    rc = LO[::-1, ::-1]; RCx = np.vstack([rc.T, np.full((1, w), -10.0)])
    best = np.full(codes.shape[0], -np.inf)
    for M in (LOx, RCx):
        sc = np.zeros((codes.shape[0], L - w + 1))
        for j in range(w):
            sc += M[codes[:, j:L - w + 1 + j], j]
        best = np.maximum(best, sc.max(1))
    return best >= thr

if stage == 'motifs':
    import twobitreader
    open(OUT / 'report.txt', 'w').close()   # fresh report; later stages append
    X = elements()
    tb = twobitreader.TwoBitFile(str(BW / 'hg19.2bit'))
    lut = np.full(256, 4, np.uint8)
    for i, b in enumerate('ACGT'): lut[ord(b)] = i; lut[ord(b.lower())] = i
    seqs, gc, cpg = [], [], []
    for r in X.itertuples():
        s = tb[r.chr][r.mid - 150:r.mid + 150].upper()
        seqs.append(np.frombuffer(s.encode(), np.uint8))
        full = tb[r.chr][r.start:r.end].upper(); n = len(full) - full.count('N')
        g, c = full.count('G'), full.count('C')
        gc.append((g + c) / max(n, 1)); cpg.append(full.count('CG') * n / max(c * g, 1))
    codes = lut[np.vstack(seqs)]
    out = pd.DataFrame({'element_id': X.element_id, 'GC_full': gc, 'CpG_oe': cpg})
    for m in MOTIFS:
        LO, thr = read_motif(MOT / f'{m}.motif')
        hits = np.concatenate([scan(codes[i:i + 2000], LO, thr) for i in range(0, len(codes), 2000)])
        out[m] = hits.astype(int)
    out.to_csv(CACHE / 'element_motifs.tsv.gz', sep='\t', index=False)
    freq = out.groupby(X.TEAD1_peak.map({True: 'TEAD1 element', False: 'non-TEAD1 element'}))[MOTIFS].mean()
    log('Motif frequency (centre ±150 bp, HOMER thresholds):', fn='report.txt')
    log(freq.round(3).to_string(), fn='report.txt')

# ------------------------------------------------------------------ helpers for later stages
def table():
    X = elements().merge(pd.read_csv(CACHE / 'element_motifs.tsv.gz', sep='\t'), on='element_id')
    X['logATAC'] = np.log2(X.ATAC_signal + 1e-3); X['logK27'] = np.log2(X.H3K27ac_signal + 1e-3)
    X['logTEAD1'] = np.log2(X.TEAD1_signal + 1e-3)
    X['GC'] = X.GC_full
    X['Ebox'] = ((X.TWIST == 1) | (X.TCF4 == 1)).astype(int)
    X['AP1any'] = ((X.AP1 == 1) | (X.FRA1 == 1) | (X.ATF3 == 1)).astype(int)
    X['TEADany'] = ((X.TEAD == 1) | (X.TEAD1 == 1)).astype(int)
    X['near20'] = ((X.near_dist <= 20000) & X.near_dT.notna()).astype(int)
    X['near_loss'] = np.where(X.near20 == 1, X.near_dT.fillna(0), 0.0)
    X['has_hub'] = X.hub_dT.notna().astype(int); X['hub0'] = X.hub_dT.fillna(0)
    return X

# ------------------------------------------------------------------ stage: models (T2)
if stage == 'models':
    import statsmodels.formula.api as smf
    X = table()
    base = 'GC + I(GC**2) + CpG_oe + logATAC + logK27 + CTCF_peak'
    specs = [
        ('non-TEAD1, motifs only', ~X.TEAD1_peak, f'dAct ~ TWIST + TCF4 + CEBP + AP1any + TEADany + {base}'),
        ('non-TEAD1, + TEAD1 loss nearby/hub', ~X.TEAD1_peak,
         f'dAct ~ TWIST + TCF4 + CEBP + AP1any + TEADany + near20 + near_loss + has_hub + hub0 + logTEAD1 + {base}'),
        ('non-TEAD1 far from TEAD (>20 kb or weak loss)', (~X.TEAD1_peak) & ((X.near_dist > 20000) | (X.near_dT > -0.75)),
         f'dAct ~ TWIST + TCF4 + CEBP + AP1any + TEADany + logTEAD1 + {base}'),
        ('TEAD1 elements, + own TEAD1 loss', X.TEAD1_peak,
         f'dAct ~ TWIST + TCF4 + CEBP + AP1any + TEADany + dT + logTEAD1 + {base}'),
    ]
    rows = []
    for nm, mask, form in specs:
        for y in ('dAct', 'dATAC', 'dK27'):
            d = X[mask].dropna(subset=[y, 'GC'] + (['dT'] if 'dT +' in form else []))
            m = smf.ols(form.replace('dAct ~', f'{y} ~'), data=d).fit(cov_type='HC3')
            for t in ('TWIST', 'TCF4', 'CEBP', 'AP1any', 'TEADany'):
                ci = m.conf_int().loc[t]
                rows.append(dict(model=nm, outcome=y, term=t, beta=m.params[t], lo=ci[0], hi=ci[1], p=m.pvalues[t], n=int(m.nobs)))
    T2 = pd.DataFrame(rows); T2.to_csv(OUT / 'T2_motif_models.tsv', sep='\t', index=False)
    log('\nT2. Element activity change ~ motif presence (+ TEAD1 loss terms, GC/CpG, baseline signals); HC3:', fn='report.txt')
    log(T2[T2.outcome == 'dAct'].assign(beta=lambda d: d.beta.round(3), lo=lambda d: d.lo.round(3), hi=lambda d: d.hi.round(3),
                                       p=lambda d: d.p.map(lambda v: f'{v:.1e}')).to_string(index=False), fn='report.txt')
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 12, 'axes.spines.top': False, 'axes.spines.right': False})
    lab = {'TWIST': 'TWIST E-box', 'TCF4': 'TCF4 E-box', 'CEBP': 'C/EBP', 'AP1any': 'AP-1', 'TEADany': 'TEAD motif'}
    mods = [s[0] for s in specs]; cols = ['#7F8C8D', '#2E86C1', '#C0392B', '#8E44AD']
    fig, ax = plt.subplots(figsize=(9, 5.6)); terms = list(lab)
    for j, (mn, c) in enumerate(zip(mods, cols)):
        sub = T2[(T2.model == mn) & (T2.outcome == 'dAct')].set_index('term')
        yy = np.arange(len(terms)) + (j - 1.5) * 0.18
        ax.errorbar(sub.loc[terms, 'beta'], yy, xerr=[sub.loc[terms, 'beta'] - sub.loc[terms, 'lo'], sub.loc[terms, 'hi'] - sub.loc[terms, 'beta']],
                    fmt='o', color=c, ms=7, capsize=3, label=mn)
    ax.axvline(0, c='k', lw=.8); ax.set_yticks(range(len(terms))); ax.set_yticklabels([lab[t] for t in terms]); ax.invert_yaxis()
    ax.set_xlabel('effect on element activity change, log2FC (95% CI)')
    ax.set_title('Motif effects with GC/CpG, baseline signal and TEAD1-loss terms in the model', fontsize=12)
    ax.legend(frameon=False, fontsize=9, loc='lower right')
    fig.tight_layout(); fig.savefig(OUT / 'fig_T2_motif_effects.png', dpi=200); plt.close(fig)

# ------------------------------------------------------------------ stage: genes (T3, T4a)
if stage == 'genes':
    import statsmodels.formula.api as smf
    X = table()[['element_id', 'TWIST', 'Ebox', 'AP1any', 'dAct']]   # TEAD1_peak comes from the links table
    L = pd.read_csv(R / 'vadim_step1_distal_landscape' / 'results' / 'element_gene_links.tsv.gz', sep='\t')
    L = L[L.link == 'HiChIP'].merge(X, on='element_id')
    L['w'] = L.abc_fraction.fillna(0)
    nonT = L[~L.TEAD1_peak]
    g = pd.DataFrame({'TWIST_share': nonT[nonT.TWIST == 1].groupby('gene_id').w.sum(),
                      'Ebox_share': nonT[nonT.Ebox == 1].groupby('gene_id').w.sum(),
                      'AP1_share': nonT[nonT.AP1any == 1].groupby('gene_id').w.sum()}).fillna(0)
    G = pd.read_csv(R / 'vadim_step2_buffering_model' / 'results' / 'model_genes_HiChIP.tsv.gz', sep='\t')
    G = G.merge(g, left_on='gene_id', right_index=True, how='left').fillna({'TWIST_share': 0, 'Ebox_share': 0, 'AP1_share': 0})
    grp = pd.read_csv(R / 'vadim_step2_buffering_model' / 'results' / 'gene_groups_for_H2.tsv.gz', sep='\t')[['gene_id', 'cls', 'group_H2', 'T']]
    G = G.merge(grp, on='gene_id', how='left'); G['cls'] = G.cls.fillna(0)
    G['key'] = G.gene_id.str.replace(r'\.\d+$', '', regex=True)
    D21 = R / 'vadim_step3_nhdf_external' / 'results' / 'step21_nhdf_de'
    for k in ('total_96h', 'TT_96h'):
        d = pd.read_csv(D21 / f'deseq2_{k}.tsv.gz', sep='\t').drop_duplicates('key').set_index('key')
        G[k] = G.key.map(d.lfc_shrunk)
    rows = []
    covT = 'dT_dist + dT_prom + prom_T + lA_T + lA_N + logTPM + prom_ATAC + prom_K27'
    for y in ('dRNA', 'total_96h', 'TT_96h'):
        for nm, sub, cov in (('TEAD1-linked genes', G[G.TEAD1_distal_gene], covT),
                             ('TEAD1-linked genes, + class', G[G.TEAD1_distal_gene], covT + ' + cls'),
                             ('genes without TEAD1 elements', G[~G.TEAD1_distal_gene], 'lA_N + logTPM + prom_ATAC + prom_K27')):
            d = sub.dropna(subset=[y])
            m = smf.ols(f'{y} ~ TWIST_share + AP1_share + {cov}', data=d).fit(cov_type='HC3')
            for t in ('TWIST_share', 'AP1_share'):
                ci = m.conf_int().loc[t]
                rows.append(dict(outcome=y, genes=nm, term=t, beta=m.params[t], lo=ci[0], hi=ci[1], p=m.pvalues[t], n=int(m.nobs)))
    T3 = pd.DataFrame(rows); T3.to_csv(OUT / 'T3_gene_models.tsv', sep='\t', index=False)
    log('\nT3. Gene dRNA ~ share of HiChIP input from non-TEAD1 TWIST-motif / AP-1-motif elements (+ TEAD1 terms); HC3:', fn='report.txt')
    log(T3.assign(beta=T3.beta.round(3), lo=T3.lo.round(3), hi=T3.hi.round(3), p=T3.p.map(lambda v: f'{v:.1e}')).to_string(index=False), fn='report.txt')
    sm = G[G['T'] == 'small']
    log('\nSmall TEAD1 tercile — mean TWIST share by group: ' + sm.groupby('group_H2').TWIST_share.mean().round(3).to_dict().__repr__(), fn='report.txt')
    # T4a: TEAD1 loss at the loci of the program TFs
    tfs = ['TWIST1', 'TWIST2', 'PRRX1', 'TCF4', 'TCF12', 'CEBPD', 'CTGF', 'CYR61']
    Lt = pd.read_csv(R / 'vadim_step1_distal_landscape' / 'results' / 'element_gene_links.tsv.gz', sep='\t')
    Lt = Lt[(Lt.link == 'HiChIP') & Lt.gene_name.isin(tfs)]
    EC = pd.read_csv(R / 'vadim_step2_buffering_model' / 'results' / 'element_changes.tsv.gz', sep='\t')[['element_id', 'dT', 'dAct']]
    Lt = Lt.merge(EC, on='element_id', how='left')
    rows = []
    for t in tfs:
        gl = G[G.gene_name == t]; ll = Lt[Lt.gene_name == t]
        rows.append(dict(gene=t, dRNA_HS68=gl.dRNA.round(2).tolist(), dT_promoter=gl.dT_prom.round(2).tolist(),
                         n_linked=len(ll), n_TEAD1_linked=int(ll.TEAD1_peak.sum()),
                         min_dT_linked=round(ll.dT.min(), 2) if ll.dT.notna().any() else None,
                         TEAD1_input_share=gl.abc_TEAD1_share_HiChIP.round(2).tolist()))
    T4 = pd.DataFrame(rows); T4.to_csv(OUT / 'T4a_tf_loci_TEAD1.tsv', sep='\t', index=False)
    log('\nT4a. TEAD1 at the loci of the program TFs (CTGF/CYR61 = classic TEAD targets for reference):', fn='report.txt')
    log(T4.to_string(index=False), fn='report.txt')
    G[['gene_id', 'gene_name', 'TWIST_share', 'Ebox_share', 'AP1_share', 'dRNA', 'total_96h', 'TT_96h']].to_csv(OUT / 'gene_motif_shares.tsv.gz', sep='\t', index=False)

# ------------------------------------------------------------------ bigWig helpers
TR = {'ATAC': ('GSM8056975_ATAC_HS68_UI_rep1', 'GSM8056976_ATAC_HS68_UI_rep2', 'GSM8056977_ATAC_HS68_HCMV_rep1', 'GSM8056978_ATAC_HS68_HCMV_rep2'),
      'H3K27ac': ('GSM8056987_H3K27ac_ChIP_HS68_UI_rep1', 'GSM8056988_H3K27ac_ChIP_HS68_UI_rep2', 'GSM8056989_H3K27ac_ChIP_HS68_HCMV_rep1', 'GSM8056990_H3K27ac_ChIP_HS68_HCMV_rep2'),
      'TEAD1': ('GSM8056995_TEAD1_ChIP_HS68_UI_rep1', 'GSM8056996_TEAD1_ChIP_HS68_UI_rep2', 'GSM8056997_TEAD1_ChIP_HS68_HCMV_rep1', 'GSM8056998_TEAD1_ChIP_HS68_HCMV_rep2')}
RNA = {'UI': ('GSM8056983_RNA_HS68_UI_rep1', 'GSM8056984_RNA_HS68_UI_rep2'), 'HCMV': ('GSM8056985_RNA_HS68_HCMV_rep1', 'GSM8056986_RNA_HS68_HCMV_rep2')}

def open_bw():
    import pyBigWig
    h = {}
    for a, fs in TR.items():
        h[a] = {'UI': [pyBigWig.open(str(BW / f'{f}.hg19.bw')) for f in fs[:2]], 'HCMV': [pyBigWig.open(str(BW / f'{f}.hg19.bw')) for f in fs[2:]]}
    h['RNA'] = {c: [pyBigWig.open(str(BW / f'{f}.hg19.{s}.bw')) for f in fs for s in ('forward_strand', 'reverse_strand')] for c, fs in RNA.items()}
    return h

def binned(handles, ch, s, e, nb, rna=False):
    vals = []
    for h in handles:
        try:
            v = np.array(h.stats(ch, int(s), int(e), nBins=nb, type='mean'), dtype=float)
        except RuntimeError:
            v = np.full(nb, np.nan)
        vals.append(np.nan_to_num(np.abs(v) if rna else v))
    v = np.array(vals)
    return v.reshape(2, -1, nb).sum(1).mean(0) if rna else v.mean(0)

# ------------------------------------------------------------------ stage: profiles
if stage == 'profiles':
    X = table()
    far = (~X.TEAD1_peak) & ((X.near_dist > 20000) | (X.near_dT > -0.75)) & (~X.CTCF_peak)
    Eg = X[far & (X.TWIST == 1) & (X.AP1any == 0)]
    Ag = X[far & (X.AP1any == 1) & (X.Ebox == 0)]
    # GC-match the AP-1 group to the E-box group
    bins = np.arange(0, 1.0001, 0.02)
    Eg = Eg.assign(b=np.digitize(Eg.GC, bins)); Ag = Ag.assign(b=np.digitize(Ag.GC, bins))
    E2, A2 = [], []
    for b in sorted(set(Eg.b) & set(Ag.b)):
        a, c = Eg[Eg.b == b], Ag[Ag.b == b]; n = min(len(a), len(c))
        E2.append(a.sample(n, random_state=b)); A2.append(c.sample(n, random_state=b + 7))
    Eg, Ag = pd.concat(E2), pd.concat(A2)
    Tg = X[X.TEAD1_peak & (X.dT < -1.5)].sample(min(800, int((X.TEAD1_peak & (X.dT < -1.5)).sum())), random_state=1)
    groups = {'non-TEAD1, TWIST E-box (no AP-1), far from TEAD1': Eg, 'non-TEAD1, AP-1 (no E-box), far from TEAD1, GC-matched': Ag,
              'TEAD1-bound, strong TEAD1 loss (reference)': Tg}
    h = open_bw(); nb = 60; half = 3000
    prof = {}
    for gname, d in groups.items():
        for a in ('H3K27ac', 'ATAC'):
            for c in ('UI', 'HCMV'):
                M = np.array([binned(h[a][c], r.chr, r.mid - half, r.mid + half, nb) for r in d.itertuples()])
                prof[(gname, a, c)] = M
    np.savez_compressed(CACHE / 'profiles.npz', **{f'{g}|{a}|{c}': v for (g, a, c), v in prof.items()})
    summ = []
    for gname, d in groups.items():
        for a in ('H3K27ac', 'ATAC'):
            ui, hc = prof[(gname, a, 'UI')][:, 25:35].mean(1), prof[(gname, a, 'HCMV')][:, 25:35].mean(1)
            summ.append(dict(group=gname, assay=a, n=len(d), centre_UI=ui.mean(), centre_HCMV=hc.mean(),
                             median_log2_ratio=np.median(np.log2((hc + 0.05) / (ui + 0.05))), GC=d.GC.mean(), DiffBind_dAct=d.dAct.median()))
    SM = pd.DataFrame(summ); SM.to_csv(OUT / 'profiles_summary.tsv', sep='\t', index=False)
    log('\nAverage profiles (centre ±500 bp); groups defined by motif, not by outcome:', fn='report.txt')
    log(SM.round(3).to_string(index=False), fn='report.txt')
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 12, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(2, 3, figsize=(14, 7.2), sharex=True)
    x = np.linspace(-half, half, nb) / 1000
    for j, gname in enumerate(groups):
        for i, a in enumerate(('H3K27ac', 'ATAC')):
            for c, col in (('UI', '#4C78A8'), ('HCMV', '#E45756')):
                M = prof[(gname, a, c)]; mu = M.mean(0); se = M.std(0) / np.sqrt(len(M))
                ax[i, j].plot(x, mu, c=col, lw=2.4, label='mock' if c == 'UI' else 'HCMV 48 h')
                ax[i, j].fill_between(x, mu - se, mu + se, color=col, alpha=.2)
            if j == 0: ax[i, j].set_ylabel(f'{a}\nmean signal')
            if i == 0: ax[i, j].set_title(gname.replace(', ', '\n', 1) + f'\n(n = {len(groups[gname])})', fontsize=11)
    for i in range(2):
        lim = max(ax[i, j].get_ylim()[1] for j in range(3))
        for j in range(3): ax[i, j].set_ylim(0, lim)
    for j in range(3): ax[1, j].set_xlabel('distance from element centre, kb')
    ax[0, 0].legend(frameon=False)
    fig.tight_layout(); fig.savefig(OUT / 'fig_profiles_Ebox_AP1_TEAD1.png', dpi=200); plt.close(fig)

# ------------------------------------------------------------------ stage: tracks
def genes_in(ch, s, e):
    rows = []
    with gzip.open(BW / 'refGene.txt.gz', 'rt') as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if f[2] != ch or int(f[5]) < s or int(f[4]) > e: continue
            rows.append(dict(name=f[12], strand=f[3], tx_s=int(f[4]), tx_e=int(f[5]),
                             ex=list(zip(map(int, f[9].strip(',').split(',')), map(int, f[10].strip(',').split(','))))))
    g = pd.DataFrame(rows)
    if g.empty: return g
    g['len'] = g.tx_e - g.tx_s
    return g.sort_values('len', ascending=False).drop_duplicates('name')

def plot_locus(h, X, ch, s, e, title, fn, highlight=()):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False})
    nb = 900; xs = np.linspace(s, e, nb) / 1e3
    rows = [('ATAC', 'UI'), ('ATAC', 'HCMV'), ('H3K27ac', 'UI'), ('H3K27ac', 'HCMV'), ('TEAD1', 'UI'), ('TEAD1', 'HCMV'), ('RNA', 'UI'), ('RNA', 'HCMV')]
    fig, ax = plt.subplots(len(rows) + 2, 1, figsize=(12, 9.5), sharex=True,
                           gridspec_kw={'height_ratios': [1] * len(rows) + [0.45, 0.8]})
    sig = {r: binned(h[r[0]][r[1]], ch, s, e, nb, rna=(r[0] == 'RNA')) for r in rows}
    for i, r in enumerate(rows):
        lim = max(np.nanmax(sig[(r[0], 'UI')]), np.nanmax(sig[(r[0], 'HCMV')])) * 1.05 or 1
        col = '#4C78A8' if r[1] == 'UI' else '#E45756'
        ax[i].fill_between(xs, 0, sig[r], color=col, lw=0); ax[i].set_ylim(0, lim)
        ax[i].set_ylabel(f"{r[0]}\n{'mock' if r[1] == 'UI' else 'HCMV'}", rotation=0, ha='right', va='center', fontsize=10)
        ax[i].set_yticks([]); ax[i].spines['left'].set_visible(False)
        for (hs, he, hc) in highlight:
            ax[i].axvspan(hs / 1e3, he / 1e3, color=hc, alpha=.12, lw=0)
    # elements
    ea = ax[len(rows)]; sub = X[(X.chr == ch) & (X.end > s) & (X.start < e)]
    for r in sub.itertuples():
        c = '#8E44AD' if r.TEAD1_peak else ('#C0392B' if r.TWIST == 1 else ('#27AE60' if r.AP1any == 1 else '#BBBBBB'))
        ea.add_patch(plt.Rectangle((r.start / 1e3, 0.1), (r.end - r.start) / 1e3, 0.8, color=c))
    ea.set_ylim(0, 1); ea.set_yticks([]); ea.set_ylabel('elements', rotation=0, ha='right', va='center', fontsize=10)
    ea.spines['left'].set_visible(False)
    # genes
    ga = ax[-1]; G = genes_in(ch, s, e)
    if len(G): G = G[~G.name.str.startswith(('LOC', 'LINC', 'MIR'))] if (~G.name.str.startswith(('LOC', 'LINC', 'MIR'))).any() else G
    for k, g in enumerate(G.itertuples()):
        yy = 0.2 + 0.3 * (k % 3)
        ga.plot([max(g.tx_s, s) / 1e3, min(g.tx_e, e) / 1e3], [yy, yy], c='k', lw=1)
        for a, b in g.ex: ga.add_patch(plt.Rectangle((a / 1e3, yy - 0.1), (b - a) / 1e3, 0.2, color='k'))
        ga.text(max(g.tx_s, s) / 1e3, yy + 0.14, g.name + (' →' if g.strand == '+' else ' ←'), fontsize=9)
    ga.set_ylim(0, 1); ga.set_yticks([]); ga.spines['left'].set_visible(False)
    ga.set_xlabel(f'{ch} position, kb (hg19)'); ga.set_xlim(s / 1e3, e / 1e3); ga.ticklabel_format(useOffset=False, style='plain', axis='x')
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color='#8E44AD', label='TEAD1-bound element'), Patch(color='#C0392B', label='non-TEAD1, TWIST E-box'),
                        Patch(color='#27AE60', label='non-TEAD1, AP-1'), Patch(color='#BBBBBB', label='other non-TEAD1')],
               loc='lower center', ncol=4, frameon=False, fontsize=10)
    fig.suptitle(title, fontsize=13)
    fig.tight_layout(rect=(0, 0.03, 1, 0.97)); fig.savefig(OUT / fn, dpi=200); plt.close(fig)

if stage == 'tracks':
    X = table(); h = open_bw()
    which = sys.argv[2] if len(sys.argv) > 2 else 'all'
    # 1. auto-pick: a falling TWIST element and a stable/gaining AP-1 element within 40 kb, both far from TEAD1 loss
    far = (~X.TEAD1_peak) & ((X.near_dist > 20000) | (X.near_dT > -0.75))
    qa = X[~X.TEAD1_peak].ATAC_signal.quantile(.6); qk = X[~X.TEAD1_peak].H3K27ac_signal.quantile(.6)
    E = X[far & (X.TWIST == 1) & (X.AP1any == 0) & (X.dAct < -0.7) & (X.ATAC_signal > qa) & (X.H3K27ac_signal > qk)]
    A = X[far & (X.AP1any == 1) & (X.Ebox == 0) & (X.dAct > 0.2) & (X.ATAC_signal > qa)]
    best = None   # strongest-falling E-box element with a strong baseline signal and an AP-1 partner within 50 kb
    for r in E.sort_values('dAct').itertuples():
        c = A[(A.chr == r.chr) & ((A.mid - r.mid).abs() < 50000)]
        if len(c):
            best = (0, r, c.loc[c.dAct.idxmax()]); break
    loci = []
    if best:
        _, r, c = best; lo, hi = min(r.mid, c.mid) - 12000, max(r.mid, c.mid) + 12000
        loci.append(('pair', r.chr, lo, hi, f'A TWIST E-box enhancer loses activity, an AP-1 enhancer nearby does not (no TEAD1 loss within 20 kb)',
                     'fig_track_Ebox_vs_AP1.png', [(r.start, r.end, '#C0392B'), (c.start, c.end, '#27AE60')]))
        log(f'\nTrack 1 pair: TWIST element {r.element_id} dAct {r.dAct:+.2f}; AP-1 element {c.element_id} dAct {c.dAct:+.2f}', fn='report.txt')
    for gname, pad, fn, ttl in (('TWIST2', 60000, 'fig_track_TWIST2.png', 'TWIST2 locus'),
                               ('CTGF', 40000, 'fig_track_CTGF.png', 'CTGF (CCN2), classic TEAD target: TEAD1 binding, H3K27ac and RNA drop')):
        g = genes_in(*{'TWIST2': ('chr2', 239700000, 239900000), 'CTGF': ('chr6', 132200000, 132300000)}[gname])
        g = g[g.name.isin({'CTGF': ['CTGF', 'CCN2']}.get(gname, [gname]))]
        if len(g):
            gg = g.iloc[0]; loci.append((gname, {'TWIST2': 'chr2', 'CTGF': 'chr6'}[gname], gg.tx_s - pad, gg.tx_e + pad, ttl, fn, []))
    for nm, ch, s, e, ttl, fn, hl in loci:
        if which in ('all', nm):
            plot_locus(h, X, ch, int(s), int(e), ttl, fn, hl); log(f'track {nm}: {ch}:{int(s)}-{int(e)} -> {fn}', fn='report.txt')
