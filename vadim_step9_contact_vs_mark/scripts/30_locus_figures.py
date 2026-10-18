#!/usr/bin/env python3
"""Step 9, part B - locus examples (B1) and the divergence figure (B2).

B1: example = smallTEAD1_manyAlt gene, 5-8 distal HiChIP links, median dAct > -0.3, dRNA < -1.5,
    locus < 500 kb; control = TEAD1_only gene with 1-2 elements whose elements and RNA both fall
    (median dAct < -1, dRNA < -1, locus < 300 kb). Candidates -> results/locus_candidates.tsv.
    Tracks (top to bottom): HiChIP arcs UI, HiChIP arcs HCMV (height = contact per million cis
    contacts, 3x3 pixels, from pooled .hic; only the gene's own HiChIP links), ATAC, H3K27ac, TEAD1,
    stranded RNA (UI filled blue, HCMV orange line; mean of replicates), gene models (refGene).
    Drawn with matplotlib + pyBigWig instead of pyGenomeTracks (arcs come from per-link .hic counts).
B2: x = dRNA of the gene; left y = mean dAct of its elements, right y = log(1 + n distal elements).

Needs results of 29_paradox.py (stages contact, models).
Run from the repo root:  python3 vadim_step9_contact_vs_mark/scripts/30_locus_figures.py [b1|b2|all]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Arc
import statsmodels.formula.api as smf

R = Path('.').resolve()
OUT = R / 'vadim_step9_contact_vs_mark' / 'results'
BW = R / '_data_local' / 'bw'
stage = sys.argv[1] if len(sys.argv) > 1 else 'all'
UI_C, HC_C, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#0b0b0b', '#52514e', '#d9d8d4'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED,
                     'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False})

L = pd.read_csv(OUT / 'links_contact.tsv.gz', sep='\t')
G = pd.read_csv(OUT / 'genes_contact.tsv.gz', sep='\t')

# ================================================================ B1
if stage in ('b1', 'all'):
    span = L.groupby('gene_id').apply(lambda d: max(d.end.max(), d.gene_tss.iloc[0]) - min(d.start.min(), d.gene_tss.iloc[0]),
                                      include_groups=False).rename('locus_span')
    C = G.merge(span, on='gene_id')
    C['role'] = np.select([(C.group_H2 == 'smallTEAD1_manyAlt') & C.n_link.between(5, 8) & (C.med_dAct > -0.3) & (C.dRNA < -1.5) & (C.locus_span < 500_000),
                           (C.group_H2 == 'TEAD1_only') & (C.n_link <= 2) & (C.med_dAct < -1) & (C.dRNA < -1) & (C.locus_span < 300_000) & (C.gene_type == 'protein_coding')],
                          ['example', 'control'], '')
    cols = ['gene_name', 'gene_id', 'role', 'group_H2', 'chr', 'gene_tss', 'strand', 'n_link', 'med_dAct', 'mean_dAct',
            'dC_gene', 'dC_med', 'dRNA', 'TPM_UI', 'TPM_HCMV', 'locus_span', 'mean_GC']
    rt = pd.read_csv(BW / 'refGene.txt.gz', sep='\t', header=None, usecols=[1, 2, 3, 4, 5, 12], names=['tx', 'chr', 'strand', 's', 'e', 'gene'])
    rt = rt[rt.tx.str.startswith('NM_')]; rt['rtss'] = np.where(rt.strand == '+', rt.s, rt.e)
    C = C.merge(rt[['gene', 'chr', 'rtss']].rename(columns={'gene': 'gene_name'}), on=['gene_name', 'chr'], how='left')
    C['d'] = (C.rtss - C.gene_tss).abs(); C = C.sort_values('d').drop_duplicates('gene_id')
    C['tss_refGene_vs_gencode_kb'] = C.d / 1000
    cols.append('tss_refGene_vs_gencode_kb')
    cand = C[C.role != ''].sort_values(['role', 'dRNA'], ascending=[False, True])[cols]
    cand.to_csv(OUT / 'locus_candidates.tsv', sep='\t', index=False)
    print(cand.to_string(index=False, float_format=lambda x: f'{x:+.2f}'))

    rg = pd.read_csv(BW / 'refGene.txt.gz', sep='\t', header=None, usecols=[1, 2, 3, 4, 5, 8, 9, 10, 12],
                     names=['tx', 'chr', 'strand', 's', 'e', 'nex', 'es', 'ee', 'gene'])
    rg = rg[rg.tx.str.startswith('NM_')]
    SIG = {'ATAC': ('GSM8056975_ATAC_HS68_UI_rep1', 'GSM8056976_ATAC_HS68_UI_rep2', 'GSM8056977_ATAC_HS68_HCMV_rep1', 'GSM8056978_ATAC_HS68_HCMV_rep2'),
           'H3K27ac': ('GSM8056987_H3K27ac_ChIP_HS68_UI_rep1', 'GSM8056988_H3K27ac_ChIP_HS68_UI_rep2',
                       'GSM8056989_H3K27ac_ChIP_HS68_HCMV_rep1', 'GSM8056990_H3K27ac_ChIP_HS68_HCMV_rep2'),
           'TEAD1': ('GSM8056995_TEAD1_ChIP_HS68_UI_rep1', 'GSM8056996_TEAD1_ChIP_HS68_UI_rep2',
                     'GSM8056997_TEAD1_ChIP_HS68_HCMV_rep1', 'GSM8056998_TEAD1_ChIP_HS68_HCMV_rep2')}
    RNA = ('GSM8056983_RNA_HS68_UI_rep1', 'GSM8056984_RNA_HS68_UI_rep2', 'GSM8056985_RNA_HS68_HCMV_rep1', 'GSM8056986_RNA_HS68_HCMV_rep2')
    H = {k: [pyBigWig.open(str(BW / f'{n}.hg19.bw')) for n in v] for k, v in SIG.items()}
    HR = {s: [pyBigWig.open(str(BW / f'{n}.hg19.{s}_strand.bw')) for n in RNA] for s in ['forward', 'reverse']}
    NB = 600

    def binned(bws, ch, s, e):
        v = np.array([np.nan_to_num(np.abs(np.array(b.stats(ch, s, e, nBins=NB, type='mean'), dtype=float))) for b in bws])
        return v[:2].mean(0), v[2:].mean(0)

    def column(axes, gid, role):
        g = G[G.gene_id == gid].iloc[0]; lk = L[L.gene_id == gid]
        ch, tss = g.chr, int(g.gene_tss)
        tx = rg[(rg.gene == g.gene_name) & (rg.chr == ch)].copy()
        tx['d'] = np.abs(np.where(tx.strand == '+', tx.s, tx.e) - tss); tx = tx.sort_values('d').head(1)
        lo = min(lk.start.min(), tss, tx.s.min()); hi = max(lk.end.max(), tss, tx.e.max())
        pad = int((hi - lo) * 0.08) + 5000; s, e = lo - pad, hi + pad
        x = np.linspace(s, e, NB)
        # arcs
        cmax = max(lk.cpm_UI.max(), lk.cpm_HCMV.max())
        for ax, col, cond in [(axes[0], UI_C, 'UI'), (axes[1], HC_C, 'HCMV')]:
            for _, r in lk.iterrows():
                a, b = sorted([tss, (r.start + r.end) / 2]); hgt = r[f'cpm_{cond}'] / cmax
                ax.add_patch(Arc(((a + b) / 2, 0), b - a, 2 * hgt, theta1=0, theta2=180, color=col, lw=1.6))
            ax.set_ylim(0, 1.08); ax.set_yticks([]); ax.spines['left'].set_visible(False)
            ax.text(0.005, 0.95, f'HiChIP {cond}', transform=ax.transAxes, va='top', fontsize=8, color=INK)
        # signals
        for ax, k in zip(axes[2:5], ['ATAC', 'H3K27ac', 'TEAD1']):
            ui, hc = binned(H[k], ch, s, e); top = max(ui.max(), hc.max()) * 1.05 or 1
            ax.fill_between(x, ui, color=UI_C, alpha=0.35, lw=0); ax.plot(x, hc, color=HC_C, lw=1.0)
            ax.set_ylim(0, top); ax.set_yticks([0, round(top, 1)]); ax.text(0.005, 0.95, k, transform=ax.transAxes, va='top', fontsize=8)
        ax = axes[5]; strand = 'forward' if g.strand == '+' else 'reverse'
        ui, hc = binned(HR[strand], ch, s, e); top = max(ui.max(), hc.max()) * 1.05 or 1
        ax.fill_between(x, ui, color=UI_C, alpha=0.35, lw=0); ax.plot(x, hc, color=HC_C, lw=1.0)
        ax.set_ylim(0, top); ax.set_yticks([0, round(top, 1)]); ax.text(0.005, 0.95, f'RNA ({g.strand})', transform=ax.transAxes, va='top', fontsize=8)
        t0 = tx.iloc[0]; ex = list(zip(map(int, t0.es.strip(',').split(',')), map(int, t0.ee.strip(',').split(','))))
        ev = [sum(np.abs(np.nan_to_num(np.array(b.values(ch, a, c)))).sum() for a, c in ex) for b in HR[strand]]
        ax.text(0.995, 0.95, f'{g.gene_name} exons: log2 HCMV/UI {np.log2((ev[2] + ev[3]) / (ev[0] + ev[1])):+.2f}',
                transform=ax.transAxes, va='top', ha='right', fontsize=7.5, color=INK)
        tss_rg = int(t0.s if t0.strand == '+' else t0.e)
        if abs(tss_rg - tss) > 5000: ax.axvline(tss_rg, color=MUTED, lw=0.8, ls='--')
        # elements: bands on every track (min. visible width), dAct labels staggered under the UI arcs
        wmin = (e - s) / 250
        for j, (_, r) in enumerate(lk.sort_values('start').iterrows()):
            c0 = (r.start + r.end) / 2; w = max(r.end - r.start, wmin)
            col = '#c7a14a' if r.TEAD1_peak else '#8a8984'
            for a2 in axes[:6]:
                a2.axvspan(c0 - w / 2, c0 + w / 2, color=col, alpha=0.30, lw=0, zorder=0)
            axes[0].text(c0, 0.06 + 0.13 * (j % 3), f'{r.dAct:+.1f}', ha='center', va='bottom', fontsize=6.5, color=INK,
                         bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=0.8))
        axes[0].axvline(tss, color=INK, lw=0.8, ls=':'); axes[1].axvline(tss, color=INK, lw=0.8, ls=':')
        # genes
        ax = axes[6]; ax.set_ylim(-1.5, 1.5); ax.set_yticks([]); ax.spines['left'].set_visible(False)
        other = rg[(rg.chr == ch) & (rg.e > s) & (rg.s < e)].drop_duplicates('gene')
        lane = 0
        for _, t in other.iterrows():
            main = t.gene == g.gene_name; yy = 0.6 if main else (-0.6 if lane % 2 else -1.1); lane += (not main)
            c = INK if main else '#9a9994'
            ax.plot([max(t.s, s), min(t.e, e)], [yy, yy], color=c, lw=0.8)
            for a, b in zip(map(int, t.es.strip(',').split(',')), map(int, t.ee.strip(',').split(','))):
                ax.add_patch(Rectangle((a, yy - 0.18), b - a, 0.36, color=c, lw=0))
            if main or (t.e - t.s) > (e - s) * 0.12:
                ax.text(min(max(t.s, s), e), yy + 0.25, t.gene + (' →' if t.strand == '+' else ' ←'), fontsize=7 if not main else 8,
                        color=c, fontweight='bold' if main else 'normal')
        for a2 in axes: a2.set_xlim(s, e)
        axes[-1].set_xticks(np.linspace(s, e, 4)); axes[-1].set_xticklabels([f'{v / 1e6:.2f}' for v in np.linspace(s, e, 4)])
        axes[-1].set_xlabel(f'{ch}, Mb')
        for a2 in axes[:-1]: a2.tick_params(axis='x', bottom=False, labelbottom=False)
        title = (f'{g.gene_name} — {role}\n{int(g.n_link)} distal elements · median ΔAct {g.med_dAct:+.2f} · '
                 f'Δcontact {g.dC_gene:+.2f} · ΔRNA {g.dRNA:+.2f}')
        axes[0].set_title(title, fontsize=9.5, loc='left', color=INK)

    def pair(ex, ct, fname):
        fig, A = plt.subplots(7, 2, figsize=(11, 7.6), sharex='col',
                              gridspec_kw=dict(height_ratios=[1.1, 1.1, 1, 1, 1, 1, 0.9], hspace=0.12, wspace=0.12))
        column(A[:, 0], G.loc[G.gene_name == ex, 'gene_id'].iloc[0], 'example (smallTEAD1_manyAlt)')
        column(A[:, 1], G.loc[G.gene_name == ct, 'gene_id'].iloc[0], 'control (few elements)')
        fig.text(0.5, 0.005, 'blue fill = uninfected, orange line = HCMV 48 h (mean of replicates); grey bands = non-TEAD1 elements, '
                 'gold = TEAD1 elements (number = element ΔAct, log2); dotted line = TSS; arc height = contact per million cis contacts (same scale UI/HCMV)',
                 ha='center', fontsize=7.5, color=MUTED)
        fig.savefig(OUT / fname, dpi=200, bbox_inches='tight'); plt.close(fig); print('saved', fname)

    PAIRS = [('OLFML3', 'COL16A1'), ('PTK7', 'RECK'), ('APOBEC3C', 'RGS2')]
    for i, (ex, ct) in enumerate(PAIRS, 1):
        pair(ex, ct, f'fig_B1_locus_{i}_{ex}_vs_{ct}.png')

# ================================================================ B2
if stage in ('b2', 'all'):
    D = G.dropna(subset=['dRNA', 'mean_dAct', 'ln_all']).copy()
    fig, A = plt.subplots(1, 2, figsize=(9.5, 4.0), sharex=True)
    for ax, y, lab in [(A[0], 'mean_dAct', 'mean ΔAct of its distal elements'), (A[1], 'ln_all', 'log(1 + n distal elements)')]:
        ax.scatter(D.dRNA, D[y], s=5, color=UI_C, alpha=0.18, lw=0)
        # binned medians along x (ventiles of dRNA)
        D['b'] = pd.qcut(D.dRNA, 20, labels=False)
        m = D.groupby('b').agg(x=('dRNA', 'median'), y=(y, 'median'))
        ax.plot(m.x, m.y, color=INK, lw=2, marker='o', ms=4)
        f = smf.ols(f'{y} ~ dRNA', data=D).fit(cov_type='HC3'); lo, hi = f.conf_int().loc['dRNA']
        # standardised slope so the two panels are comparable
        z = smf.ols(f'{y} ~ dRNA', data=D.assign(**{y: (D[y] - D[y].mean()) / D[y].std()})).fit(cov_type='HC3')
        zl, zh = z.conf_int().loc['dRNA']
        ax.text(0.02, 0.97, f'slope {f.params["dRNA"]:+.3f} [{lo:+.3f}; {hi:+.3f}]\nstandardised {z.params["dRNA"]:+.3f} [{zl:+.3f}; {zh:+.3f}] SD per log2\n'
                f'Spearman ρ = {D[[y, "dRNA"]].corr("spearman").iloc[0, 1]:+.2f}', transform=ax.transAxes, va='top', fontsize=8.5, color=INK)
        ax.set_ylabel(lab); ax.set_xlabel('ΔRNA of the gene, log2 HCMV/UI'); ax.grid(axis='y', color=GRID, lw=0.6)
        ax.set_xlim(D.dRNA.quantile(0.005), D.dRNA.quantile(0.995))
        ax.set_ylim(D[y].quantile(0.005), D[y].quantile(0.995) * (1.15 if y == 'ln_all' else 1))
    A[0].set_title('State of its elements (mean ΔAct)', loc='left', fontsize=10)
    A[1].set_title('Number of its elements', loc='left', fontsize=10)
    fig.text(0.5, -0.03, f'{len(D)} genes with ≥1 distal HiChIP link; dots = genes, line = medians in 20 bins of ΔRNA',
             ha='center', fontsize=8, color=MUTED)
    fig.tight_layout(); fig.savefig(OUT / 'fig_B2_state_vs_number.png', dpi=200, bbox_inches='tight'); plt.close(fig)
    print('saved fig_B2_state_vs_number.png')
