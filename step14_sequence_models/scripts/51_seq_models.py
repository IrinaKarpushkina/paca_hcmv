#!/usr/bin/env python3
"""Step 14 - sequence models over raw genomic tracks: does ORDER along the genome add information, and do they
learn the landscape-size penalty without any element calling?
Architectures: cnn_bilstm (conv stem + bidirectional LSTM) and cnn_transformer (conv stem + 2-layer transformer
with learned positional embedding); both end in attention pooling + gene context vector (same 16 gene/promoter
features as step 13). Order: 'true' or 'shuffled' (fixed random permutation of the 500 bins per gene: same content,
no order). Chromosome-held-out CV (step-13 folds), 2 seeds.
For true-order models, on held-out genes: gradient x input attribution by position; in silico deletion of the gene's
own active bins and insertion of copies of them into empty distal bins.
Usage: python 51_seq_models.py <tracks.npz> <step13_inputs_dir> <out_dir> <arch> <order> [n_threads]
"""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, torch, torch.nn as nn
sys.path.insert(0, str(Path(__file__).parent))
from common import chrom_folds, r2, GENE, TEAD, PROMCHG

TR, INP, OUT, ARCH, ORDER = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], sys.argv[5]
NT = int(sys.argv[6]) if len(sys.argv) > 6 else 8; torch.set_num_threads(NT)
OUT.mkdir(parents=True, exist_ok=True); TAG = f'{ARCH}_{ORDER}'
REP = open(OUT / f'report_{TAG}.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); REP.write(s + '\n'); REP.flush()

Z = np.load(TR, allow_pickle=True); X = Z['X'].astype(np.float32); CH = list(Z['channels'])
G = pd.read_csv(INP / 'genes.tsv.gz', sep='\t'); assert (G.gene_id.values == Z['gene_id']).all()
NB, NC = X.shape[1], X.shape[2]; MID = NB // 2
mu, sd = X.mean((0, 1)), X.std((0, 1)); sd[sd == 0] = 1; XS = (X - mu) / sd
# active bins (for in silico tests): ATAC_UI and K27_UI both in the genome-wide top 10 %, > 4 kb from the TSS
thrA, thrK = np.quantile(X[:, :, 0], 0.9), np.quantile(X[:, :, 2], 0.9)
dist_ok = np.abs(np.arange(NB) - MID) > 2
ACTIVE = (X[:, :, 0] > thrA) & (X[:, :, 2] > thrK) & dist_ok[None, :]
if ORDER == 'shuffled':
    rng0 = np.random.default_rng(2024)
    perm = np.stack([rng0.permutation(NB) for _ in range(len(G))])
    XS = np.take_along_axis(XS, perm[:, :, None], 1)
fold = chrom_folds(G, 5)
y_all = G.dRNA.to_numpy(np.float32)
CF = GENE + TEAD + PROMCHG
log(f'{TAG}: genes {len(G)}, tracks {X.shape}, channels {CH}; active bins per gene median {np.median(ACTIVE.sum(1)):.0f}')


class Net(nn.Module):
    def __init__(self, arch, nc, dc, h=64, drop=0.1):
        super().__init__(); self.arch = arch
        self.stem = nn.Sequential(nn.Conv1d(nc, 32, 7, padding=3), nn.ReLU(), nn.Conv1d(32, 32, 7, padding=3), nn.ReLU(),
                                  nn.MaxPool1d(4), nn.Conv1d(32, 48, 5, padding=2), nn.ReLU(), nn.MaxPool1d(2))
        if arch == 'cnn_bilstm':
            self.seq = nn.LSTM(48, h // 2, batch_first=True, bidirectional=True)
        else:
            self.proj = nn.Linear(48, h); self.pos = nn.Parameter(torch.zeros(1, NB // 8, h))
            self.seq = nn.TransformerEncoder(nn.TransformerEncoderLayer(h, 4, 128, drop, batch_first=True), 2)
        self.att = nn.Linear(h, 1)
        self.ctx = nn.Sequential(nn.Linear(dc, 32), nn.ReLU())
        self.head = nn.Sequential(nn.Linear(h + 32, h), nn.ReLU(), nn.Dropout(drop), nn.Linear(h, 1))

    def forward(self, x, c):
        z = self.stem(x.transpose(1, 2)).transpose(1, 2)               # B, L', 48
        z = self.seq(z)[0] if self.arch == 'cnn_bilstm' else self.seq(self.proj(z) + self.pos[:, :z.shape[1]])
        w = torch.softmax(self.att(z).squeeze(-1), 1)
        return self.head(torch.cat([(w.unsqueeze(-1) * z).sum(1), self.ctx(c)], 1)).squeeze(-1)


def ctx_matrix(tr):
    C = G[CF].to_numpy(float); med = np.nanmedian(C[tr], 0); C = np.where(np.isfinite(C), C, med)
    m, s = C[tr].mean(0), C[tr].std(0); s[s == 0] = 1
    return torch.tensor(((C - m) / s).astype(np.float32))


def train(tr, seed, xt, ct, yt):
    torch.manual_seed(seed); rng = np.random.default_rng(seed)
    idx = np.flatnonzero(tr); rng.shuffle(idx); nv = len(idx) // 10; va, trn = idx[:nv], idx[nv:]
    net = Net(ARCH, NC, ct.shape[1]); opt = torch.optim.Adam(net.parameters(), 1e-3, weight_decay=1e-4)
    best, state, wait = 1e9, None, 0
    for ep in range(60):
        net.train(); rng.shuffle(trn)
        for b in range(0, len(trn), 64):
            i = trn[b:b + 64]; opt.zero_grad()
            loss = ((net(xt[i], ct[i]) - yt[i]) ** 2).mean(); loss.backward(); opt.step()
        net.eval()
        with torch.no_grad(): vl = np.mean([((net(xt[va[j:j+256]], ct[va[j:j+256]]) - yt[va[j:j+256]]) ** 2).mean().item() for j in range(0, len(va), 256)])
        if vl < best - 1e-5: best, state, wait = vl, {k: v.clone() for k, v in net.state_dict().items()}, 0
        else:
            wait += 1
            if wait >= 8: break
    net.load_state_dict(state); net.eval(); return net, ep + 1


def predict(net, xt, ct, idx):
    with torch.no_grad():
        return np.concatenate([net(xt[idx[j:j+256]], ct[idx[j:j+256]]).numpy() for j in range(0, len(idx), 256)])


t0 = time.time(); xt = torch.tensor(XS); yt = torch.tensor(np.nan_to_num(y_all))
P = np.full(len(G), np.nan); ATT = []; DEL = []; INS = []
for f in range(5):
    tr, te = np.isfinite(y_all) & (fold != f), np.flatnonzero(fold == f)
    ct = ctx_matrix(tr); ps = []
    for s in [1, 2]:
        net, ne = train(tr, s, xt, ct, yt); ps.append(predict(net, xt, ct, te))
        log(f'  fold {f} seed {s}: {ne} epochs ({time.time()-t0:.0f}s)')
        if ORDER != 'true': continue
        rng = np.random.default_rng(10 * f + s)
        # attribution: gradient x input, summed over channels, |.| and signed for chromatin channels
        sub = te[:600]; xi = xt[sub].clone().requires_grad_(True)
        net(xi, ct[sub]).sum().backward()
        gx = (xi.grad * xi).detach().numpy()
        ATT.append(dict(abs=np.abs(gx).sum(2).mean(0), atac_ui=gx[:, :, 0].mean(0), k27_ui=gx[:, :, 2].mean(0),
                        hichip_ui=gx[:, :, 8].mean(0), at_active=(np.abs(gx).sum(2) * ACTIVE[sub]).sum() / np.abs(gx).sum()))
        base = predict(net, xt, ct, te)
        # deletion: replace k of the gene's own active bins with the gene's median (background) bin
        cand = te[ACTIVE[te].sum(1) >= 4]
        for k in [1, 2, 4]:
            x2 = xt[cand].clone()
            for j, g in enumerate(cand):
                bins = rng.choice(np.flatnonzero(ACTIVE[g]), k, replace=False)
                x2[j, bins] = xt[g].median(0).values
            with torch.no_grad(): pd_ = net(x2, ct[cand]).numpy()
            DEL += [dict(fold=f, seed=s, gene=int(g), k=k, delta=float(a - b)) for g, a, b in zip(cand, pd_, base[np.searchsorted(te, cand)])]
        # insertion: copy k of the gene's own active bins into random empty distal bins (> 20 kb from the TSS)
        empty_ok = np.abs(np.arange(NB) - MID) > 10
        for k in [1, 2, 4, 8]:
            x2 = xt[cand].clone()
            for j, g in enumerate(cand):
                src = rng.choice(np.flatnonzero(ACTIVE[g]), k, replace=True)
                dst = rng.choice(np.flatnonzero(~ACTIVE[g] & empty_ok), k, replace=False)
                x2[j, dst] = xt[g, src]
            with torch.no_grad(): pi = net(x2, ct[cand]).numpy()
            INS += [dict(fold=f, seed=s, gene=int(g), k=k, delta=float(a - b)) for g, a, b in zip(cand, pi, base[np.searchsorted(te, cand)])]
    P[te] = np.mean(ps, 0)

ok = np.isfinite(y_all)
log(f'\n{TAG}: out-of-fold R2 = {r2(y_all[ok], P[ok]):.4f}')
pd.DataFrame({'gene_id': G.gene_id, 'pred': P}).to_csv(OUT / f'oof_{TAG}.tsv.gz', sep='\t', index=False)
H = G[G.h1_set == 1]; d = pd.DataFrame({'v': P[H.index], 'm': H.manyAlt.values, 'a': H.dT_dist.values, 'b': H.dT_prom.values, 'c': H.cls.values}).dropna()
Xh = np.column_stack([np.ones(len(d)), d.m, d.a, d.b, d.c]); bh = np.linalg.lstsq(Xh, d.v, rcond=None)[0]
log(f'H1 contrast on OOF predictions (manyAlt - TEAD1-only): {bh[1]:+.3f} (observed -0.246)')
if ORDER == 'true':
    A = pd.DataFrame({'pos_kb': (np.arange(NB) - MID) * 2, 'abs_attr': np.mean([a['abs'] for a in ATT], 0),
                      'atac_ui': np.mean([a['atac_ui'] for a in ATT], 0), 'k27_ui': np.mean([a['k27_ui'] for a in ATT], 0),
                      'hichip_ui': np.mean([a['hichip_ui'] for a in ATT], 0)})
    A.to_csv(OUT / f'attribution_{TAG}.tsv', sep='\t', index=False)
    log(f'share of |attribution| on active bins: {np.mean([a["at_active"] for a in ATT]):.3f} (active bins are {ACTIVE.mean():.3f} of all bins)')
    up, dn = A.abs_attr[A.pos_kb < -4].sum(), A.abs_attr[A.pos_kb > 4].sum()
    log(f'|attribution| upstream {up:.3f} vs downstream {dn:.3f}; within +-20 kb {A.abs_attr[A.pos_kb.abs() <= 20].sum() / A.abs_attr.sum():.3f} of total')
    for nm, L_ in [('deletion', DEL), ('insertion', INS)]:
        D = pd.DataFrame(L_); D.to_csv(OUT / f'insilico_{nm}_{TAG}.tsv.gz', sep='\t', index=False)
        g = D.groupby(['gene', 'k']).delta.mean().unstack()
        log(f'\nin silico {nm} of k own active bins (held-out genes with >= 4 active bins, n = {len(g)}): change in prediction')
        for k in g.columns:
            v = g[k]; bs = [v.sample(frac=1, replace=True, random_state=i).mean() for i in range(500)]
            log(f'  k = {k}: mean {v.mean():+.4f} [{np.percentile(bs, 2.5):+.4f}; {np.percentile(bs, 97.5):+.4f}], share > 0: {(v > 0).mean():.2f}')
log(f'\ndone in {time.time()-t0:.0f}s')
