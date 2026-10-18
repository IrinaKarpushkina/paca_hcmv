#!/usr/bin/env python3
"""Step 9, part A - the element/expression paradox of smallTEAD1_manyAlt genes.

Fact (step 4): distal elements of smallTEAD1_manyAlt genes fall LESS than those of other TEAD1 genes
(dAct -0.22 vs -0.48; ATAC +0.19), but their RNA falls MORE (H1 effect, -0.27).
Four explanations are tested on existing data:
  V1 seq   - sequence composition: are manyAlt elements GC/CpG-richer? GC-matched comparison.
  V2 contact (priority) - per-link change of HiChIP contact strength (pooled .hic, UI vs HCMV,
           scaled to total cis contacts); does it differ by group and predict dRNA at fixed dAct etc.
  V3 weak  - many weak vs few strong: predicted sum(abc_fraction x dAct) vs observed dRNA;
           |dAct| distribution and share below DiffBind detection.
  V4 select - selection/regression to the mean: control for baseline element signal.
Groups are taken as fixed on 3 Oct: vadim_step2_buffering_model/results/gene_groups_for_H2.tsv.gz.

Stages: elements | contact | models | weak | all
Run from the repo root:  python3 vadim_step9_contact_vs_mark/scripts/29_paradox.py elements
"""
import sys, math
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

R = Path('.').resolve()
OUT = R / 'vadim_step9_contact_vs_mark' / 'results'; OUT.mkdir(parents=True, exist_ok=True)
GEO = R / '_data_local' / 'geo'
stage = sys.argv[1] if len(sys.argv) > 1 else 'all'
rng = np.random.default_rng(9)
MANY, ONLY = 'smallTEAD1_manyAlt', 'TEAD1_only'

def log(*a, st=None):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    with open(OUT / f'report_{st or stage}.txt', 'a') as fh: fh.write(s + '\n')

def fit(df, formula, label, keep, st=None):
    m = smf.ols(formula, data=df).fit(cov_type='HC3')
    log(f'  {label} (n={int(m.nobs)})', st=st)
    for k in keep:
        lo, hi = m.conf_int().loc[k]
        log(f'      {k:28s} {m.params[k]:+.3f} [{lo:+.3f}; {hi:+.3f}]  p={m.pvalues[k]:.1e}', st=st)
    return m

def boot_gene(df, formula, term, B=1000, key='gene_id'):
    """Bootstrap over genes (whole genes resampled) for link-level models."""
    ids = df[key].unique(); idx = {g: np.flatnonzero(df[key].to_numpy() == g) for g in ids}
    out = []
    for _ in range(B):
        take = np.concatenate([idx[g] for g in rng.choice(ids, len(ids))])
        out.append(smf.ols(formula, data=df.iloc[take]).fit().params[term])
    return np.percentile(out, [2.5, 97.5])

def mwu(a, b):
    a, b = pd.Series(a).dropna(), pd.Series(b).dropna()
    return stats.mannwhitneyu(a, b).pvalue if len(a) and len(b) else np.nan

def gc_matched(df, flag, ycols, bins=np.arange(0, 1.0001, 0.02), gc='GC_full', B=200):
    """Exact GC matching in 0.02 bins: in every bin draw min(n1, n0) from each side; repeat B times."""
    d = df.dropna(subset=[gc]).copy(); d['b'] = np.digitize(d[gc], bins)
    res = {y: [] for y in ycols}; nm = 0
    for _ in range(B):
        pick1, pick0 = [], []
        for b, g in d.groupby('b'):
            i1 = g.index[g[flag]]; i0 = g.index[~g[flag]]; k = min(len(i1), len(i0))
            if k: pick1 += list(rng.choice(i1, k, replace=False)); pick0 += list(rng.choice(i0, k, replace=False))
        nm = len(pick1)
        for y in ycols:
            res[y].append(d.loc[pick1, y].median() - d.loc[pick0, y].median())
    return nm, {y: (np.median(v), *np.percentile(v, [2.5, 97.5])) for y, v in res.items()}

# ---------------------------------------------------------------- shared inputs
groups = pd.read_csv(R / 'vadim_step2_buffering_model/results/gene_groups_for_H2.tsv.gz', sep='\t')
genes7 = pd.read_csv(R / 'vadim_step7_h1_mechanism/results/genes_final.tsv.gz', sep='\t')
links = pd.read_csv(R / 'vadim_step1_distal_landscape/results/element_gene_links.tsv.gz', sep='\t')
links = links[links.link == 'HiChIP'].copy()
ech = pd.read_csv(R / 'vadim_step2_buffering_model/results/element_changes.tsv.gz', sep='\t')
mot = pd.read_csv(R / '_data_local/cache/element_motifs.tsv.gz', sep='\t')[['element_id', 'GC_full', 'CpG_oe']]
ann = pd.read_csv(R / 'vadim_step4_nontead1_elements/results/elements_annotated.tsv.gz', sep='\t',
                  usecols=['element_id', 'ecat', 'logATAC', 'logK27', 'activity', 'hub_dT'])
EL = ech.merge(mot, on='element_id', how='left').merge(ann, on='element_id', how='left')

LK = (links[['gene_id', 'gene_name', 'element_id', 'chr', 'start', 'end', 'TEAD1_peak', 'cc', 'distance', 'abc_fraction']]
      .merge(groups[['gene_id', 'group_H2', 'T', 'alt']], on='gene_id', how='left')
      .merge(EL.drop(columns=['TEAD1_peak']), on='element_id', how='left'))
gtss = pd.read_csv(R / 'vadim_step1_distal_landscape/results/gene_landscape.tsv.gz', sep='\t', usecols=['gene_id', 'gene_tss'])
LK = LK.merge(gtss, on='gene_id', how='left')

# ================================================================ V1 + V4: elements
if stage in ('elements', 'all'):
    st = 'elements'; (OUT / f'report_{st}.txt').write_text('')
    log('V1 / V4 - element composition, GC-matched and baseline-adjusted comparison', st=st)
    # (a) element level, non-TEAD1 elements as in step 4
    E = EL[EL.ecat.isin(['nonT_of_smallT_manyAlt', 'nonT_of_other_TEAD1_genes'])].copy()
    E['many'] = E.ecat == 'nonT_of_smallT_manyAlt'
    rows = []
    for c in ['GC_full', 'CpG_oe', 'logATAC', 'logK27', 'dAct', 'dATAC', 'dK27']:
        a, b = E.loc[E.many, c], E.loc[~E.many, c]
        rows.append(dict(set='nonTEAD1 elements', var=c, manyAlt=a.median(), other_TEAD1_genes=b.median(), p_MWU=mwu(a, b)))
    # (b) link level: all elements of manyAlt genes vs of TEAD1_only genes (incl. TEAD1 elements)
    LG = LK[LK.group_H2.isin([MANY, ONLY])].drop_duplicates(['group_H2', 'element_id']).copy()
    LG['many'] = LG.group_H2 == MANY
    for c in ['GC_full', 'CpG_oe', 'logATAC', 'logK27', 'dAct', 'dATAC', 'dK27']:
        a, b = LG.loc[LG.many, c], LG.loc[~LG.many, c]
        rows.append(dict(set='all elements of gene group', var=c, manyAlt=a.median(), other_TEAD1_genes=b.median(), p_MWU=mwu(a, b)))
    T = pd.DataFrame(rows); T.to_csv(OUT / 'V1_composition.tsv', sep='\t', index=False)
    log(f'\n(a) non-TEAD1 elements: manyAlt n={int(E.many.sum())}, other TEAD1 genes n={int((~E.many).sum())}', st=st)
    log(f'(b) all linked elements: manyAlt genes n={int(LG.many.sum())}, TEAD1_only genes n={int((~LG.many).sum())}', st=st)
    log('    (column "other_TEAD1_genes" = other TEAD1 genes for (a), TEAD1_only genes for (b))', st=st)
    log(T.to_string(index=False, float_format=lambda x: f'{x:+.3f}' if abs(x) > 1e-3 else f'{x:.1e}'), st=st)

    for name, D in [('(a) non-TEAD1 elements', E), ('(b) all elements, manyAlt vs TEAD1_only', LG)]:
        D = D.reset_index(drop=True)
        nm, res = gc_matched(D, 'many', ['dAct', 'dATAC', 'dK27'])
        log(f'\nGC-matched {name} (0.02 bins on GC_full, {nm} per side, 200 draws): median difference manyAlt - other [95 % draw interval]', st=st)
        for y, (m, lo, hi) in res.items(): log(f'      {y:6s} {m:+.3f} [{lo:+.3f}; {hi:+.3f}]', st=st)
        log(f'  OLS, {name}:', st=st)
        D['many_i'] = D.many.astype(int)
        for y in ['dAct', 'dATAC', 'dK27']:
            fit(D, f'{y} ~ many_i', f'{y}: raw', ['many_i'], st=st)
            fit(D, f'{y} ~ many_i + GC_full + I(GC_full**2) + CpG_oe', f'{y}: + GC, GC^2, CpG (V1)', ['many_i'], st=st)
            fit(D, f'{y} ~ many_i + GC_full + I(GC_full**2) + CpG_oe + logATAC + logK27', f'{y}: + baseline ATAC/K27 (V4)', ['many_i'], st=st)
    # V4: regression to the mean - is the change correlated with the baseline at all?
    log('\nV4: change vs baseline signal, all 44 012 elements (Spearman):', st=st)
    for y, x in [('dK27', 'logK27'), ('dATAC', 'logATAC'), ('dAct', 'logK27')]:
        d = EL[[y, x]].dropna(); log(f'      rho({y}, {x}) = {stats.spearmanr(d[y], d[x])[0]:+.3f}', st=st)
    EL.to_csv(OUT / 'elements_with_composition.tsv.gz', sep='\t', index=False)

# ================================================================ V2: per-link contact from .hic
if stage in ('contact', 'all'):
    import hicstraw
    st = 'contact'; (OUT / f'report_{st}.txt').write_text('')
    RES = 10000
    log(f'V2 - per-link HiChIP contact, pooled .hic (GSE254737), raw counts at {RES // 1000} kb, UI vs HCMV', st=st)
    H = {c: hicstraw.HiCFile(str(GEO / f'GSE254737_H3K27ac_HiChIP_HS68_{c}_pooled.hg19.KR_normalized.hic')) for c in ['UI', 'HCMV']}
    chroms = sorted(LK.chr.unique())
    L = LK.drop_duplicates(['gene_id', 'element_id']).copy()
    L['tb'] = (L.gene_tss // RES) * RES; L['eb'] = (((L.start + L.end) // 2) // RES) * RES
    L['lo'] = np.minimum(L.tb, L.eb); L['hi'] = np.maximum(L.tb, L.eb)
    tot = {}
    BAND, STEP = 2_000_000, 10_000_000

    def band_records(mzd, chrom_len):
        """All upper-triangle pixels with 0 < d <= BAND; returns dict and their total."""
        d, s = {}, 0.0
        for s0 in range(0, chrom_len + 1, STEP):
            for r in mzd.getRecords(s0, s0 + STEP - 1, s0, s0 + STEP - 1 + BAND):
                x, y = min(r.binX, r.binY), max(r.binX, r.binY)
                if not (s0 <= x < s0 + STEP) or y - x > BAND or (x, y) in d: continue
                d[(x, y)] = r.counts
                if y > x: s += r.counts
        return d, s

    def nb(d, a, b, k):
        return sum(d.get((a + i * RES, b + j * RES), 0.0) for i in range(-k, k + 1) for j in range(-k, k + 1))

    for c in ['UI', 'HCMV']:
        clen = {x.name: x.length for x in H[c].getChromosomes()}
        raw = np.zeros(len(L)); raw9 = np.zeros(len(L)); kr = np.full(len(L), np.nan); band = 0.0
        for ch in chroms:
            cn = ch.replace('chr', ''); sel = np.flatnonzero((L.chr == ch).to_numpy())
            dr, sr = band_records(H[c].getMatrixZoomData(cn, cn, 'observed', 'NONE', 'BP', RES), clen[cn])
            dk, _ = band_records(H[c].getMatrixZoomData(cn, cn, 'observed', 'KR', 'BP', RES), clen[cn])
            band += sr
            lo, hi = L.lo.to_numpy()[sel], L.hi.to_numpy()[sel]
            raw[sel] = [dr.get((x, y), 0.0) for x, y in zip(lo, hi)]
            raw9[sel] = [nb(dr, x, y, 1) for x, y in zip(lo, hi)]
            kr[sel] = [dk.get((x, y), 0.0) for x, y in zip(lo, hi)]
        L[f'raw_{c}'] = raw; L[f'raw9_{c}'] = raw9; L[f'kr_{c}'] = kr; tot[c] = dict(band=band)
        log(f'    {c}: off-diagonal contacts within 2 Mb on linked chromosomes {band:.4e}', st=st)
    # also neighbouring-bin sum (3x3) to reduce sparsity is done via KR as a check; scaling factors:
    sUI, sHC = tot['UI']['band'], tot['HCMV']['band']
    log(f'  ratio of totals HCMV/UI = {sHC / sUI:.3f}', st=st)
    # contacts per million cis contacts (<= 2 Mb); 3x3 neighbourhood (30 kb x 30 kb) is the main measure
    L['cpm_UI'] = L.raw9_UI / sUI * 1e6; L['cpm_HCMV'] = L.raw9_HCMV / sHC * 1e6
    L['cpm1_UI'] = L.raw_UI / sUI * 1e6; L['cpm1_HCMV'] = L.raw_HCMV / sHC * 1e6
    PC = 0.5 / sUI * 1e6 * 9                       # pseudocount: half a read per pixel
    L['dC'] = np.log2((L.cpm_HCMV + PC) / (L.cpm_UI + PC))
    L['dC1'] = np.log2((L.cpm1_HCMV + PC / 9) / (L.cpm1_UI + PC / 9))
    L['dC_kr'] = np.log2((L.kr_HCMV + 1) / (L.kr_UI + 1))
    L.to_csv(OUT / 'links_contact.tsv.gz', sep='\t', index=False)
    pd.DataFrame(tot).to_csv(OUT / 'contact_totals.tsv', sep='\t')
    log(f'  links {len(L)}; median raw counts 10 kb pixel UI {L.raw_UI.median():.0f} / HCMV {L.raw_HCMV.median():.0f}; '
        f'3x3 UI {L.raw9_UI.median():.0f} / HCMV {L.raw9_HCMV.median():.0f}; zero 3x3 UI {(L.raw9_UI == 0).mean():.3f}', st=st)
    log(f'  median dC (log2 HCMV/UI, per million cis): 3x3 {L.dC.median():+.3f}; 1 pixel {L.dC1.median():+.3f}; KR {L.dC_kr.median():+.3f}', st=st)
    log(f'  rho(dC 3x3, dC 1 pixel) = {stats.spearmanr(L.dC, L.dC1)[0]:+.3f}; rho(dC, dC_KR) = {stats.spearmanr(L.dC, L.dC_kr)[0]:+.3f}', st=st)
    log(f'  rho(raw UI 10 kb, FitHiChIP cc UI) = {stats.spearmanr(L.raw_UI, L.cc)[0]:+.3f}  (sanity check of the bin mapping)', st=st)

# ================================================================ V2 models
if stage in ('models', 'all'):
    st = 'models'; (OUT / f'report_{st}.txt').write_text('')
    L = pd.read_csv(OUT / 'links_contact.tsv.gz', sep='\t')
    L['logD'] = np.log10(L.distance.clip(lower=5000))
    log('V2 - does contact change differ by group and predict dRNA?', st=st)
    # (1) link level: distribution by group, distance-adjusted
    log('\n(1) Per-link dC (log2 HCMV/UI, scaled to total cis contacts within 2 Mb):', st=st)
    tab = L.groupby('group_H2').agg(n_links=('dC', 'size'), n_genes=('gene_id', 'nunique'),
                                     dC_median=('dC', 'median'), dC_mean=('dC', 'mean'),
                                     frac_down=('dC', lambda s: (s < 0).mean()), frac_down1=('dC', lambda s: (s < -1).mean()),
                                     dCkr_median=('dC_kr', 'median'), raw_UI_median=('raw_UI', 'median'),
                                     dAct_median=('dAct', 'median'), dist_median=('distance', 'median'))
    log(tab.to_string(float_format=lambda x: f'{x:+.3f}'), st=st); tab.to_csv(OUT / 'V2_contact_by_group.tsv', sep='\t')
    a, b = L.loc[L.group_H2 == MANY, 'dC'], L.loc[L.group_H2 == ONLY, 'dC']
    log(f'  manyAlt vs TEAD1_only: MWU p={mwu(a, b):.1e}', st=st)
    LM = L[L.group_H2.isin([MANY, ONLY])].copy(); LM['many_i'] = (LM.group_H2 == MANY).astype(int)
    LM['logUI'] = np.log2(LM.cpm_UI + 0.05)
    m = fit(LM, 'dC ~ many_i + logD + logUI', 'link dC ~ manyAlt + log distance + log UI contact', ['many_i'], st=st)
    ci = boot_gene(LM, 'dC ~ many_i + logD + logUI', 'many_i', B=500)
    log(f'      gene-bootstrap 95 % CI for many_i: [{ci[0]:+.3f}; {ci[1]:+.3f}]', st=st)
    fit(LM.assign(TEAD1_i=LM.TEAD1_peak.astype(int)), 'dC ~ many_i + TEAD1_i + logD + logUI + dAct', '  + TEAD1 element + dAct', ['many_i', 'TEAD1_i', 'dAct'], st=st)
    # (2) mark vs contact at link level: how do dC and dAct relate
    d = L[['dC', 'dAct']].dropna(); log(f'\n  rho(dC, dAct) per link = {stats.spearmanr(d.dC, d.dAct)[0]:+.3f} (n={len(d)})', st=st)

    # (3) gene level: aggregate contact change, then predict dRNA
    L['w'] = L.abc_fraction.fillna(0)
    g = L.groupby('gene_id').apply(lambda d: pd.Series(dict(
        dC_gene=np.log2((d.cpm_HCMV.sum() + 0.05) / (d.cpm_UI.sum() + 0.05)),
        dC_wmean=np.average(d.dC, weights=d.w) if d.w.sum() > 0 else d.dC.mean(),
        dC_med=d.dC.median(), frac_lost=(d.dC < -1).mean(),
        sum_UI=d.cpm_UI.sum())), include_groups=False).reset_index()
    G = genes7.merge(g, on='gene_id', how='inner')
    G['l_sumUI'] = np.log2(G.sum_UI + 0.05)
    G.to_csv(OUT / 'genes_contact.tsv.gz', sep='\t', index=False)
    log('\n(3) Gene-level contact change (sum of scaled contacts over its HiChIP links):', st=st)
    gt = G.groupby('group_H2').agg(n=('dC_gene', 'size'), dC_gene=('dC_gene', 'median'), dC_wmean=('dC_wmean', 'median'),
                                   frac_lost=('frac_lost', 'median'), med_dAct=('med_dAct', 'median'), dRNA=('dRNA', 'median'))
    log(gt.to_string(float_format=lambda x: f'{x:+.3f}'), st=st); gt.to_csv(OUT / 'V2_gene_contact_by_group.tsv', sep='\t')
    a, b = G.loc[G.group_H2 == MANY, 'dC_gene'], G.loc[G.group_H2 == ONLY, 'dC_gene']
    log(f'  dC_gene manyAlt vs TEAD1_only: MWU p={mwu(a, b):.1e}', st=st)

    base = 'dT_dist + dT_prom + logTPM + prom_CpG_oe + prom_ATAC + prom_K27 + log_len + C(cls)'
    seqv = 'mean_GC + mean_dAct'
    H = G.dropna(subset=['dC_gene', 'mean_GC', 'mean_dAct', 'prom_CpG_oe', 'log_len']).copy()
    log('\n  dRNA models (all genes with HiChIP links; HC3):', st=st)
    fit(H, f'dRNA ~ dC_gene + {base}', 'dRNA ~ dC_gene + step-7 covariates', ['dC_gene'], st=st)
    fit(H, f'dRNA ~ dC_gene + {seqv} + {base}', '  + mean dAct, mean GC of its elements', ['dC_gene', 'mean_dAct', 'mean_GC'], st=st)
    fit(H, f'dRNA ~ dC_gene + l_sumUI + ln_all + {seqv} + {base}', '  + landscape size (ln_all) and UI contact', ['dC_gene', 'ln_all', 'l_sumUI', 'mean_dAct'], st=st)
    fit(H, f'dRNA ~ dC_wmean + ln_all + {seqv} + {base}', '  ABC-weighted mean dC instead', ['dC_wmean', 'ln_all'], st=st)
    # does contact change explain the H1 contrast?
    S = H[H.group_H2.isin([MANY, ONLY])].copy(); S['many_i'] = (S.group_H2 == MANY).astype(int)
    log('\n  H1 contrast (manyAlt vs TEAD1_only):', st=st)
    fit(S, f'dRNA ~ many_i + {base}', 'dRNA ~ manyAlt + covariates', ['many_i'], st=st)
    fit(S, f'dRNA ~ many_i + dC_gene + {seqv} + {base}', '  + dC_gene + mean dAct + GC', ['many_i', 'dC_gene', 'mean_dAct'], st=st)
    fit(S, f'dRNA ~ many_i + dC_gene + ln_all + {seqv} + {base}', '  + landscape size', ['many_i', 'dC_gene', 'ln_all'], st=st)
    # deciles of dC_gene
    H['dec'] = pd.qcut(H.dC_gene, 10, labels=False, duplicates='drop') + 1
    dt = H.groupby('dec').agg(dC_gene=('dC_gene', 'median'), dRNA=('dRNA', 'median'), n_elem=('n_all', 'median'), n=('dRNA', 'size'))
    log('\n  dRNA by decile of gene contact change:', st=st); log(dt.to_string(float_format=lambda x: f'{x:+.3f}'), st=st)
    dt.to_csv(OUT / 'V2_dRNA_by_contact_change_decile.tsv', sep='\t')

# ================================================================ V3: many weak vs few strong
if stage in ('weak', 'all'):
    st = 'weak'; (OUT / f'report_{st}.txt').write_text('')
    log('V3 - many weak vs few strong: predicted sum(abc_fraction x dAct) vs observed dRNA', st=st)
    L = LK.dropna(subset=['dAct']).copy(); L['w'] = L.abc_fraction.fillna(0)
    g = L.groupby('gene_id').apply(lambda d: pd.Series(dict(
        pred=(d.w * d.dAct).sum(), pred_unw=d.dAct.sum(), n=len(d),
        frac_sub1=(d.dK27.abs() < 1).mean(), frac_dn_sub=((d.dK27 < 0) & (d.dK27 > -1)).mean(),
        frac_dn_det=(d.dK27 <= -1).mean())), include_groups=False).reset_index()
    G = groups.merge(g, on='gene_id').merge(genes7[['gene_id', 'ln_all', 'logTPM', 'prom_CpG_oe', 'log_len', 'cls', 'prom_ATAC', 'prom_K27']], on='gene_id', how='left')
    tab = G.groupby('group_H2').agg(n=('pred', 'size'), n_elem=('n', 'median'), pred_abc=('pred', 'median'), pred_sum=('pred_unw', 'median'),
                                    dRNA=('dRNA', 'median'), frac_absK27_lt1=('frac_sub1', 'median'),
                                    frac_down_subthr=('frac_dn_sub', 'median'), frac_down_detected=('frac_dn_det', 'median'))
    log(tab.to_string(float_format=lambda x: f'{x:+.3f}'), st=st); tab.to_csv(OUT / 'V3_weak_vs_strong.tsv', sep='\t')
    log('  pred_abc = sum(abc_fraction x dAct) over HiChIP links; pred_sum = unweighted sum of dAct;', st=st)
    log('  detection: DiffBind call in the paper = FDR<0.01 and |FC|>=2, i.e. |dK27| >= 1.', st=st)
    for gname in [MANY, ONLY, 'other']:
        d = G[G.group_H2 == gname]
        log(f'  {gname:20s} rho(dRNA, pred_abc)={stats.spearmanr(d.dRNA, d.pred)[0]:+.3f}  rho(dRNA, pred_sum)={stats.spearmanr(d.dRNA, d.pred_unw)[0]:+.3f}', st=st)
    S = G[G.group_H2.isin([MANY, ONLY])].dropna(subset=['log_len', 'prom_CpG_oe']).copy(); S['many_i'] = (S.group_H2 == MANY).astype(int)
    fit(S, 'dRNA ~ many_i + dT_dist + dT_prom + logTPM + prom_CpG_oe + log_len', 'dRNA ~ manyAlt + covariates', ['many_i'], st=st)
    fit(S, 'dRNA ~ many_i + pred + dT_dist + dT_prom + logTPM + prom_CpG_oe + log_len', '  + predicted ABC-weighted loss', ['many_i', 'pred'], st=st)
    fit(S, 'dRNA ~ many_i + pred_unw + dT_dist + dT_prom + logTPM + prom_CpG_oe + log_len', '  + unweighted sum of dAct', ['many_i', 'pred_unw'], st=st)
    fit(S, 'dRNA ~ many_i + frac_dn_sub + n + dT_dist + dT_prom + logTPM + prom_CpG_oe + log_len', '  + share of sub-threshold decreases + n', ['many_i', 'frac_dn_sub', 'n'], st=st)
    # |dAct| distribution
    E = LK[LK.group_H2.isin([MANY, ONLY])].drop_duplicates(['group_H2', 'element_id'])
    q = E.groupby('group_H2').dAct.describe(percentiles=[.1, .25, .5, .75, .9])
    log('\n  dAct distribution of linked elements:', st=st); log(q.to_string(float_format=lambda x: f'{x:+.3f}'), st=st)
    G.to_csv(OUT / 'genes_predicted_loss.tsv.gz', sep='\t', index=False)

# ================================================================ V2 control: is contact loss just anchor H3K27ac loss?
if stage in ('anchor', 'all'):
    st = 'anchor'; (OUT / f'report_{st}.txt').write_text('')
    log('V2 control - H3K27ac HiChIP: is the contact change an echo of H3K27ac loss at the two anchors?', st=st)
    L = pd.read_csv(OUT / 'links_contact.tsv.gz', sep='\t')
    L = L.merge(genes7[['gene_id', 'dprom_K27', 'dprom_ATAC', 'dRNA', 'logTPM']], on='gene_id', how='left')
    L['logD'] = np.log10(L.distance.clip(lower=5000)); L['logUI'] = np.log2(L.cpm_UI + 1e-3)
    m = fit(L, 'dC ~ dK27 + dATAC + dprom_K27 + dprom_ATAC + logD + logUI', 'link dC ~ anchor changes (element dK27/dATAC, promoter dK27/dATAC)',
            ['dK27', 'dATAC', 'dprom_K27', 'dprom_ATAC', 'logD', 'logUI'], st=st)
    log(f'      R2 = {m.rsquared:.3f}', st=st)
    d = L.dropna(subset=['dK27', 'dATAC', 'dprom_K27', 'dprom_ATAC']).copy()
    d['dC_res'] = smf.ols('dC ~ dK27 + dATAC + dprom_K27 + dprom_ATAC + logD + logUI', data=d).fit().resid
    g = d.groupby('gene_id').agg(dC_res=('dC_res', 'mean')).reset_index()
    G = pd.read_csv(OUT / 'genes_contact.tsv.gz', sep='\t').merge(g, on='gene_id', how='inner')
    base = 'dT_dist + dT_prom + logTPM + prom_CpG_oe + prom_ATAC + prom_K27 + log_len + C(cls)'
    H = G.dropna(subset=['dC_gene', 'mean_GC', 'mean_dAct', 'prom_CpG_oe', 'log_len', 'dprom_K27', 'dprom_ATAC']).copy()
    log('\n  gene-level dRNA:', st=st)
    fit(H, f'dRNA ~ dC_gene + mean_dAct + mean_GC + {base}', 'dRNA ~ dC_gene (as in models)', ['dC_gene'], st=st)
    fit(H, f'dRNA ~ dC_gene + dprom_K27 + dprom_ATAC + mean_dAct + mean_GC + {base}', '  + promoter dK27, dATAC', ['dC_gene', 'dprom_K27', 'dprom_ATAC', 'mean_dAct'], st=st)
    fit(H, f'dRNA ~ dC_res + dprom_K27 + dprom_ATAC + mean_dAct + mean_GC + ln_all + {base}', '  residual contact (anchors removed) + landscape size',
        ['dC_res', 'dprom_K27', 'ln_all', 'mean_dAct'], st=st)
    S = H[H.group_H2.isin([MANY, ONLY])].copy(); S['many_i'] = (S.group_H2 == MANY).astype(int)
    log('\n  residual contact by group (link mean per gene): ' +
        ', '.join(f'{k} {v:+.3f}' for k, v in S.groupby('group_H2').dC_res.median().items()) +
        f'; MWU p={mwu(S.dC_res[S.many_i == 1], S.dC_res[S.many_i == 0]):.1e}', st=st)
    fit(S, f'dRNA ~ many_i + dC_res + dprom_K27 + mean_dAct + mean_GC + {base}', 'H1 contrast + residual contact', ['many_i', 'dC_res'], st=st)
