#!/usr/bin/env python3
"""Step 13b v2 (no baseMean, 6 GroupKFold chromosome blocks, chromosome bootstrap) - element-set neural network (deep sets with attention), no engineered landscape summaries.
Each gene = set of its HiChIP-linked distal elements (strand-aware signed distance, contact, activity, TEAD1, changes,
GC/CpG, motifs, sharing) + a gene/promoter context vector. Pooling variants:
  context_only  - no elements
  mean          - attention-weighted mean of element embeddings: sees WHAT the inputs are, not HOW MANY
  sum           - sum of element embeddings: can also see how many
  mean+sum      - both
  sum_noTEAD1   - mean+sum without any TEAD1 information (element TEAD1 peak/loss/motif, promoter TEAD1, dT_dist)
Chromosome-held-out CV (same folds as 41_gbm.py), 3 seeds per fold, early stopping on an inner validation split.
Counterfactuals on held-out genes: random subsets of a gene's own elements (dose within gene) and removal of one
TEAD1 vs one non-TEAD1 element (identity).
Usage: python 42_set_model.py <inputs_dir> <out_dir> [n_threads]
"""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, torch, torch.nn as nn
sys.path.insert(0, str(Path(__file__).parent))
import common
common.GENE.remove('lbm')                      # v2: no DESeq2 baseMean
from common import load, folds6, chrom_boot, r2, GENE, TEAD, PROMCHG

INP, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
NT = int(sys.argv[3]) if len(sys.argv) > 3 else 8; torch.set_num_threads(NT)
REP = open(OUT / 'report_set_model_v2.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); REP.write(s + '\n'); REP.flush()

G, E = load(INP)
EF = ['log_dist', 'downstream', 'log_cc', 'activity', 'TEAD1_peak', 'dT', 'dT_obs', 'dATAC', 'dK27', 'dAct', 'dC',
      'GC_full', 'CpG_oe', 'TWIST', 'TCF4', 'TEAD', 'AP1', 'CEBP', 'log_n_genes']
EF_NOT = [c for c in EF if c not in ('TEAD1_peak', 'dT', 'dT_obs', 'TEAD')]
CF = GENE + TEAD + PROMCHG
CF_NOT = GENE + PROMCHG
LMAX = int(E.groupby('gene_id').size().max())
gidx = {g: i for i, g in enumerate(G.gene_id)}
E = E[E.gene_id.isin(gidx)].copy(); E['gi'] = E.gene_id.map(gidx); E['slot'] = E.groupby('gi').cumcount()
Ez = E[EF].astype(float); Ez = (Ez - Ez.mean()) / Ez.std().replace(0, 1)
XE = np.zeros((len(G), LMAX, len(EF)), np.float32); XE[E.gi.values, E.slot.values] = Ez.values
MASK = np.zeros((len(G), LMAX), bool); MASK[E.gi.values, E.slot.values] = True
ISTEAD1 = np.zeros((len(G), LMAX), bool); ISTEAD1[E.gi.values, E.slot.values] = E.TEAD1_peak.values == 1
NEL = MASK.sum(1)
fold = folds6(G); NF = 6
log(f'genes {len(G)}, max elements {LMAX}, element features {len(EF)}, context features {len(CF)}')


class SetNet(nn.Module):
    def __init__(self, de, dc, pool, h=64, drop=0.1):
        super().__init__(); self.pool = pool
        self.phi = nn.Sequential(nn.Linear(de, h), nn.ReLU(), nn.Dropout(drop), nn.Linear(h, h), nn.ReLU())
        self.att = nn.Linear(h, 1)
        self.ctx = nn.Sequential(nn.Linear(dc, h), nn.ReLU())
        din = h + h * ('mean' in pool) + h * ('sum' in pool)
        self.rho = nn.Sequential(nn.Linear(din, h), nn.ReLU(), nn.Dropout(drop), nn.Linear(h, 1))

    def forward(self, xe, m, xc):
        parts = [self.ctx(xc)]
        if self.pool != 'context_only':
            z = self.phi(xe)
            if 'mean' in self.pool:
                a = self.att(z).squeeze(-1).masked_fill(~m, -1e9); w = torch.softmax(a, 1)
                parts.append((w.unsqueeze(-1) * z).sum(1))
            if 'sum' in self.pool:
                parts.append((z * m.unsqueeze(-1)).sum(1) / 10.0)
        return self.rho(torch.cat(parts, 1)).squeeze(-1)


def ctx_matrix(cols, tr):
    X = G[cols].to_numpy(float); med = np.nanmedian(X[tr], 0); X = np.where(np.isfinite(X), X, med)
    mu, sd = X[tr].mean(0), X[tr].std(0); sd[sd == 0] = 1
    return ((X - mu) / sd).astype(np.float32)


def train(var, y, tr, seed):
    torch.manual_seed(seed); rng = np.random.default_rng(seed)
    pool = 'mean+sum' if var == 'sum_noTEAD1' else var
    ef = [EF.index(c) for c in (EF_NOT if var == 'sum_noTEAD1' else EF)]
    xc = torch.tensor(ctx_matrix(CF_NOT if var == 'sum_noTEAD1' else CF, tr))
    xe = torch.tensor(XE[:, :, ef]); mk = torch.tensor(MASK); yt = torch.tensor(y, dtype=torch.float32)
    idx = np.flatnonzero(tr); rng.shuffle(idx); nv = len(idx) // 10; va, trn = idx[:nv], idx[nv:]
    net = SetNet(len(ef), xc.shape[1], pool); opt = torch.optim.Adam(net.parameters(), 1e-3, weight_decay=1e-4)
    best, bstate, wait = 1e9, None, 0
    for ep in range(150):
        net.train(); rng.shuffle(trn)
        for b in range(0, len(trn), 128):
            i = trn[b:b + 128]; opt.zero_grad()
            loss = ((net(xe[i], mk[i], xc[i]) - yt[i]) ** 2).mean(); loss.backward(); opt.step()
        net.eval()
        with torch.no_grad(): vl = ((net(xe[va], mk[va], xc[va]) - yt[va]) ** 2).mean().item()
        if vl < best - 1e-5: best, bstate, wait = vl, {k: v.clone() for k, v in net.state_dict().items()}, 0
        else:
            wait += 1
            if wait >= 12: break
    net.load_state_dict(bstate); net.eval()
    return net, xe, mk, xc


VARS = ['context_only', 'mean', 'sum', 'mean+sum', 'sum_noTEAD1']
SEEDS = [1, 2, 3]
t0 = time.time(); PRED, rows, CF_dose, CF_id = {}, [], [], []
for yc in ['dRNA', 'mle_TT_72h']:
    y = G[yc].to_numpy(float); ok = np.isfinite(y)
    for var in VARS:
        p = np.full(len(G), np.nan)
        for f in range(NF):
            tr, te = ok & (fold != f), np.flatnonzero(fold == f)
            ps = []
            for s in SEEDS:
                net, xe, mk, xc = train(var, np.nan_to_num(y), tr, s)
                with torch.no_grad():
                    ps.append(net(xe[te], mk[te], xc[te]).numpy())
                    if yc == 'dRNA' and var == 'mean+sum':
                        rng = np.random.default_rng(100 + s)
                        # (a) dose within gene: random subsets of k of the gene's own elements
                        big = te[NEL[te] >= 8]
                        for k in [1, 2, 4, 8]:
                            for rep in range(5):
                                m2 = np.zeros_like(MASK[big])
                                for j, g in enumerate(big):
                                    m2[j, rng.choice(np.flatnonzero(MASK[g]), k, replace=False)] = True
                                pk = net(xe[big], torch.tensor(m2), xc[big]).numpy()
                                CF_dose += [dict(fold=f, seed=s, gene=int(g), k=k, rep=rep, pred=float(v)) for g, v in zip(big, pk)]
                        # (b) identity: remove one TEAD1 vs one non-TEAD1 element (genes with both)
                        both = te[(ISTEAD1[te] & MASK[te]).any(1) & (~ISTEAD1[te] & MASK[te]).any(1)]
                        full = net(xe[both], mk[both], xc[both]).numpy()
                        for kind, sel in [('TEAD1', ISTEAD1), ('nonTEAD1', ~ISTEAD1 & MASK)]:
                            m2 = MASK[both].copy()
                            for j, g in enumerate(both):
                                m2[j, rng.choice(np.flatnonzero(sel[g] & MASK[g]))] = False
                            pr = net(xe[both], torch.tensor(m2), xc[both]).numpy()
                            CF_id += [dict(fold=f, seed=s, gene=int(g), removed=kind, delta=float(b - a)) for g, a, b in zip(both, full, pr)]
            p[te] = np.mean(ps, 0)
        PRED[(yc, var)] = p
        rows.append(dict(outcome=yc, variant=var, R2=r2(y, p), n=int(ok.sum())))
        log(f'{yc:10s} {var:13s} R2 = {r2(y, p):.4f}   ({time.time()-t0:.0f}s)')
R2 = pd.DataFrame(rows); R2.to_csv(OUT / 'set_model_r2_v2.tsv', sep='\t', index=False)
pd.DataFrame({f'{a}|{b}': v for (a, b), v in PRED.items()}).assign(gene_id=G.gene_id).to_csv(OUT / 'set_model_oof_predictions_v2.tsv.gz', sep='\t', index=False)

rng = np.random.default_rng(7)
log('\n1. Paired bootstrap dR2 (out of sample)')
for yc in ['dRNA', 'mle_TT_72h']:
    y = G[yc].to_numpy(float); idx = np.flatnonzero(np.isfinite(y))
    for a, b in [('mean', 'context_only'), ('sum', 'context_only'), ('sum', 'mean'), ('mean+sum', 'mean'), ('mean+sum', 'sum_noTEAD1')]:
        pa, pb = PRED[(yc, a)], PRED[(yc, b)]; est = r2(y[idx], pa[idx]) - r2(y[idx], pb[idx]); bs = []
        for _ in range(500):
            i = chrom_boot(G.chr.values, idx, rng); bs.append(r2(y[i], pa[i]) - r2(y[i], pb[i]))
        log(f'  {yc:10s} {a:9s} - {b:13s} {est:+.4f} [{np.percentile(bs,2.5):+.4f}; {np.percentile(bs,97.5):+.4f}]')

H = G[G.h1_set == 1]
def contrast(v):
    d = pd.DataFrame({'v': v, 'm': H.manyAlt.values, 'a': H.dT_dist.values, 'b': H.dT_prom.values, 'c': H.cls.values}).dropna()
    X = np.column_stack([np.ones(len(d)), d.m, d.a, d.b, d.c]); b = np.linalg.lstsq(X, d.v, rcond=None)[0]
    e = d.v - X @ b; XtXi = np.linalg.pinv(X.T @ X); hh = np.einsum('ij,jk,ik->i', X, XtXi, X)
    S = X * (e / (1 - hh)).to_numpy()[:, None]; se = np.sqrt(np.diag(XtXi @ (S.T @ S) @ XtXi))
    return f'{b[1]:+.3f} [{b[1]-1.96*se[1]:+.3f}; {b[1]+1.96*se[1]:+.3f}]'
log('\n2. H1 contrast (manyAlt vs TEAD1-only, small TEAD1 tercile) on out-of-fold predictions')
log(f'  observed dRNA          {contrast(H.dRNA.values)}')
for var in VARS: log(f'  {var:22s} {contrast(PRED[("dRNA", var)][H.index])}')

D = pd.DataFrame(CF_dose); D.to_csv(OUT / 'counterfactual_dose_within_gene_v2.tsv.gz', sep='\t', index=False)
g = D.groupby(['gene', 'k']).pred.mean().unstack(); rel = g.sub(g[1], axis=0)
log(f'\n3. Within-gene dose (held-out genes with >= 8 elements, n = {len(g)}): predicted dRNA with k random own elements, relative to k = 1')
for k in rel.columns:
    v = rel[k]; log(f'  k = {k}: mean {v.mean():+.3f}, median {v.median():+.3f}, share of genes lower than k=1: {(v < 0).mean():.2f}')
I = pd.DataFrame(CF_id); I.to_csv(OUT / 'counterfactual_identity_v2.tsv.gz', sep='\t', index=False)
gi = I.groupby(['gene', 'removed']).delta.mean().unstack()
d = gi.TEAD1 - gi.nonTEAD1
log(f'\n4. Identity (held-out genes with both kinds, n = {len(gi)}): change in prediction after removing ONE element')
log(f'  remove TEAD1 element:     mean {gi.TEAD1.mean():+.4f}')
log(f'  remove non-TEAD1 element: mean {gi.nonTEAD1.mean():+.4f}')
log(f'  difference (TEAD1 - nonTEAD1): mean {d.mean():+.4f}, 95% bootstrap CI '
    f'[{np.percentile([d.sample(frac=1, replace=True, random_state=i).mean() for i in range(1000)], 2.5):+.4f}; '
    f'{np.percentile([d.sample(frac=1, replace=True, random_state=i).mean() for i in range(1000)], 97.5):+.4f}]')
log(f'\ndone in {time.time()-t0:.0f}s')
