"""Shared helpers for step 13 (features, CV folds, metrics)."""
import numpy as np, pandas as pd
from pathlib import Path

BINS = [0, 1e4, 5e4, 2e5, 1e6, np.inf]
BLAB = ['0-10k', '10-50k', '50-200k', '200k-1M', '>1M']
GENE = ['logTPM', 'lbm', 'prom_CpG_oe', 'prom_GC', 'log_len', 'log_exons', 'prom_ATAC', 'prom_K27', 'prom_TEAD1_UI_bw', 'cls']
TEAD = ['prom_T', 'dT_prom', 'dT_dist']
PROMCHG = ['dprom_ATAC', 'dprom_K27', 'dprom_TEAD1']
OUTCOMES = ['dRNA', 'mle_total_72h', 'mle_total_96h', 'mle_TT_72h', 'mle_TT_96h']


def load(inp):
    inp = Path(inp)
    return (pd.read_csv(inp / 'genes.tsv.gz', sep='\t'), pd.read_csv(inp / 'elements.tsv.gz', sep='\t'))


def landscape_features(G, E):
    """Strand-aware multi-scale landscape features. Returns (feature frame indexed like G, dict of groups)."""
    E = E.copy()
    E['bin'] = pd.cut(E.offset.abs(), BINS, labels=BLAB, right=False)
    E['side'] = np.where(E.downstream == 1, 'down', 'up')
    E['cc'] = np.expm1(E.log_cc)
    g = E.groupby(['gene_id', 'side', 'bin'], observed=False)
    agg = pd.DataFrame({'n': g.size(), 'cc': g.cc.sum(), 'act': g.activity.sum(), 'nT': g.TEAD1_peak.sum()})
    W = agg.unstack(['side', 'bin'])
    W.columns = [f'{a}_{s}_{b}' for a, s, b in W.columns]
    W = W.reindex(G.gene_id).fillna(0)
    for c in W.columns:
        if c.startswith(('cc_', 'act_')): W[c] = np.log1p(W[c])
    t = E.groupby('gene_id')
    tot = pd.DataFrame({
        'ln_n': np.log1p(t.size()), 'l_cc_tot': np.log1p(t.cc.sum()), 'l_act_tot': np.log1p(t.activity.sum()),
        'n_up': t.size() - t.downstream.sum(), 'n_down': t.downstream.sum(),
    }).reindex(G.gene_id)
    tot['n_up'] = np.log1p(tot.n_up); tot['n_down'] = np.log1p(tot.n_down)
    # size-free description of the landscape (means/shares only)
    w = E.assign(wc=E.cc / E.groupby('gene_id').cc.transform('sum'))
    comp = pd.DataFrame({
        'mean_act': t.activity.mean(), 'max_act': t.activity.max(), 'mean_logdist': t.log_dist.mean(),
        'share_down': t.downstream.mean(), 'share_TEAD1': t.TEAD1_peak.mean(),
        'cc_share_TEAD1': w.assign(x=w.wc * w.TEAD1_peak).groupby('gene_id').x.sum(),
        'share_AP1': t.AP1.mean(), 'share_TCF4': t.TCF4.mean(), 'share_TWIST': t.TWIST.mean(), 'share_CEBP': t.CEBP.mean(),
        'mean_GC': t.GC_full.mean(), 'mean_CpG': t.CpG_oe.mean(), 'mean_shared': t.log_n_genes.mean(),
    }).reindex(G.gene_id)
    chg = pd.DataFrame({
        'mean_dAct': t.dAct.mean(), 'mean_dK27': t.dK27.mean(), 'mean_dATAC': t.dATAC.mean(), 'mean_dC': t.dC.mean(),
        'wmean_dAct': w.assign(x=w.wc * w.dAct).groupby('gene_id').x.sum(),
    }).reindex(G.gene_id)
    F = pd.concat([W, tot, comp, chg], axis=1); F.index = G.index
    size_cols = [c for c in W.columns if c.startswith(('n_', 'cc_'))] + ['ln_n', 'l_cc_tot', 'n_up', 'n_down']
    groups = {
        'GENE': GENE, 'TEAD': TEAD, 'PROMCHG': PROMCHG,
        'SIZE': size_cols,
        'ACT': [c for c in W.columns if c.startswith('act_')] + ['l_act_tot'],
        'NT': [c for c in W.columns if c.startswith('nT_')],
        'COMP': list(comp.columns), 'CHG': list(chg.columns),
    }
    return F, groups


def collapse_side(F, groups):
    """Same features with up/down summed (tests whether the side carries information)."""
    out = {}
    for a in ['n', 'cc', 'act', 'nT']:
        for b in BLAB:
            u, d = F[f'{a}_up_{b}'], F[f'{a}_down_{b}']
            out[f'{a}_both_{b}'] = (u + d) if a in ('n', 'nT') else np.log1p(np.expm1(u) + np.expm1(d))
    X = pd.DataFrame(out, index=F.index)
    g2 = {'SIZE': [c for c in X.columns if c.startswith(('n_', 'cc_'))] + ['ln_n', 'l_cc_tot'],
          'ACT': [c for c in X.columns if c.startswith('act_')] + ['l_act_tot'], 'NT': [c for c in X.columns if c.startswith('nT_')]}
    return pd.concat([X, F[['ln_n', 'l_cc_tot', 'l_act_tot']]], axis=1), g2


def chrom_folds(G, k=5, seed=0):
    """Assign whole chromosomes to k folds, balancing gene counts."""
    cnt = G.chr.value_counts()
    rng = np.random.default_rng(seed); order = list(cnt.index); rng.shuffle(order)
    order = sorted(order, key=lambda c: -cnt[c])
    load_, fold = np.zeros(k), {}
    for c in order:
        f = int(np.argmin(load_)); fold[c] = f; load_[f] += cnt[c]
    return G.chr.map(fold).to_numpy()


def r2(y, p):
    m = np.isfinite(y) & np.isfinite(p); y, p = y[m], p[m]
    return 1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def ols_fit_predict(Xtr, ytr, Xte):
    med = np.nanmedian(Xtr, axis=0); med = np.where(np.isfinite(med), med, 0)
    Xtr = np.where(np.isfinite(Xtr), Xtr, med); Xte = np.where(np.isfinite(Xte), Xte, med)
    mu, sd = Xtr.mean(0), Xtr.std(0); sd[sd == 0] = 1
    A = np.column_stack([np.ones(len(Xtr)), (Xtr - mu) / sd]); B = np.column_stack([np.ones(len(Xte)), (Xte - mu) / sd])
    b = np.linalg.lstsq(A, ytr, rcond=None)[0]
    return B @ b


# ---- v2 (comparable with step 11): 6 chromosome blocks via GroupKFold, chromosome bootstrap, no baseMean
def folds6(G):
    from sklearn.model_selection import GroupKFold
    f = np.full(len(G), -1)
    for k, (_, te) in enumerate(GroupKFold(n_splits=6).split(G, groups=G.chr.values)): f[te] = k
    return f


def chrom_boot(chrs, idx, rng):
    """Resample whole chromosomes (with replacement) among the genes in idx."""
    by = {}
    for i in idx: by.setdefault(chrs[i], []).append(i)
    keys = list(by)
    return np.concatenate([by[k] for k in rng.choice(keys, len(keys))])
