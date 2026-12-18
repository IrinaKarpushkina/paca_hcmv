#!/usr/bin/env python3
"""Step 14b - robustness of the sequence-model conclusions to known weaknesses of each architecture.
Modes (how the 500 bins are presented):
  true          original order
  shuffled      all bins permuted per gene (composition kept, order and distance lost)
  distal20/50   only bins farther than 20 / 50 kb from the TSS permuted; the promoter neighbourhood stays in place
  shuffled_pos  all bins permuted, but each bin carries its original signed distance to the TSS as an extra channel
Window: +-W kb around the TSS (centre crop of the 500-bin track).
Targets:
  real          HS68 dRNA
  syn_order     planted effect that needs ORDER: an active bin 20-100 kb upstream with no CTCF-high bin between it and the TSS
  syn_dist      planted effect that needs POSITION only: number of active bins 50-150 kb downstream
  syn_count     planted effect that needs neither: number of active bins with any HiChIP contact to the TSS
  Synthetic y = sqrt(0.10) * z(effect) + sqrt(0.90) * noise, so the attainable out-of-fold R2 is 0.10.
In silico insertion / deletion of own active bins is run for target syn_count (validation: the planted sign is known)
and real, true order.
Usage: python 53_robustness.py <tracks.npz> <step13_inputs> <out_dir> <arch> <mode> <window_kb> <target> [n_threads]
"""
import sys, time, json
from pathlib import Path
import numpy as np, pandas as pd, torch, torch.nn as nn
sys.path.insert(0, str(Path(__file__).parent))
from common import chrom_folds, r2, GENE, TEAD, PROMCHG

TR, INP, OUT, ARCH, MODE, WKB, TARGET = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], sys.argv[5], int(sys.argv[6]), sys.argv[7]
NT = int(sys.argv[8]) if len(sys.argv) > 8 else 8; torch.set_num_threads(NT)
OUT.mkdir(parents=True, exist_ok=True); TAG = f'{TARGET}__{ARCH}__{MODE}__w{WKB}'
SEEDS = [1, 2, 3]
REP = open(OUT / f'report_{TAG}.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); REP.write(s + '\n'); REP.flush()

Z = np.load(TR, allow_pickle=True); X0 = Z['X'].astype(np.float32)
G = pd.read_csv(INP / 'genes.tsv.gz', sep='\t'); assert (G.gene_id.values == Z['gene_id']).all()
NB0 = X0.shape[1]; MID0 = NB0 // 2
# ---- definitions on the full, unshuffled track (2 kb bins; index > MID = downstream)
thrA, thrK, thrC = np.quantile(X0[:, :, 0], 0.9), np.quantile(X0[:, :, 2], 0.9), np.quantile(X0[:, :, 6], 0.95)
pos0 = np.arange(NB0) - MID0
ACTIVE0 = (X0[:, :, 0] > thrA) & (X0[:, :, 2] > thrK) & (np.abs(pos0) > 2)[None, :]
CTCFHI = X0[:, :, 6] > thrC
rng_s = np.random.default_rng(99)
if TARGET == 'syn_order':
    eff = np.zeros(len(G))
    for i in range(len(G)):
        up = np.flatnonzero(ACTIVE0[i] & (pos0 <= -10) & (pos0 >= -50))
        for a in up:
            if not CTCFHI[i, a + 1:MID0].any(): eff[i] = 1; break
elif TARGET == 'syn_dist':
    eff = (ACTIVE0 & (pos0 >= 25)[None, :] & (pos0 <= 75)[None, :]).sum(1).astype(float)
elif TARGET == 'syn_count':
    eff = (ACTIVE0 & (X0[:, :, 8] > 0)).sum(1).astype(float)
if TARGET == 'real':
    y_all = G.dRNA.to_numpy(np.float32)
else:
    z = (eff - eff.mean()) / eff.std()
    y_all = (np.sqrt(0.10) * z + np.sqrt(0.90) * rng_s.standard_normal(len(G))).astype(np.float32)
    log(f'synthetic {TARGET}: effect mean {eff.mean():.3f}, sd {eff.std():.3f}, share > 0 {(eff > 0).mean():.3f}; ceiling R2 0.10')
# ---- window crop
H = WKB * 1000 // 2000
X = X0[:, MID0 - H:MID0 + H, :].copy(); ACTIVE = ACTIVE0[:, MID0 - H:MID0 + H]; NB = X.shape[1]; MID = NB // 2
pos = (np.arange(NB) - MID).astype(np.float32)
mu, sd = X.mean((0, 1)), X.std((0, 1)); sd[sd == 0] = 1; XS = (X - mu) / sd
if MODE == 'shuffled_pos':
    XS = np.concatenate([XS, np.broadcast_to((pos / NB)[None, :, None], (len(G), NB, 1))], 2).astype(np.float32)
rngp = np.random.default_rng(2024)
if MODE in ('shuffled', 'shuffled_pos'):
    perm = np.stack([rngp.permutation(NB) for _ in range(len(G))])
elif MODE.startswith('distal'):
    keep = int(MODE[6:]) * 1000 // 2000
    far = np.flatnonzero(np.abs(pos) > keep)
    perm = np.tile(np.arange(NB), (len(G), 1))
    for i in range(len(G)): perm[i, far] = rngp.permutation(far)
else:
    perm = None
if perm is not None: XS = np.take_along_axis(XS, perm[:, :, None], 1)
NC = XS.shape[2]; fold = chrom_folds(G, 5); CF = GENE + TEAD + PROMCHG
log(f'{TAG}: tracks {XS.shape}, genes {len(G)}')


class Net(nn.Module):
    def __init__(self, arch, nc, dc, L, h=64, drop=0.1):
        super().__init__(); self.arch = arch
        self.stem = nn.Sequential(nn.Conv1d(nc, 32, 7, padding=3), nn.ReLU(), nn.Conv1d(32, 32, 7, padding=3), nn.ReLU(),
                                  nn.MaxPool1d(4), nn.Conv1d(32, 48, 5, padding=2), nn.ReLU(), nn.MaxPool1d(2))
        Lp = (L // 4) // 2
        if arch == 'cnn_bilstm':
            self.seq = nn.LSTM(48, h // 2, batch_first=True, bidirectional=True)
        else:
            self.proj = nn.Linear(48, h); self.pos = nn.Parameter(torch.zeros(1, Lp, h))
            self.seq = nn.TransformerEncoder(nn.TransformerEncoderLayer(h, 4, 128, drop, batch_first=True), 2)
        self.att = nn.Linear(h, 1); self.ctx = nn.Sequential(nn.Linear(dc, 32), nn.ReLU())
        self.head = nn.Sequential(nn.Linear(h + 32, h), nn.ReLU(), nn.Dropout(drop), nn.Linear(h, 1))

    def forward(self, x, c):
        z = self.stem(x.transpose(1, 2)).transpose(1, 2)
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
    net = Net(ARCH, NC, ct.shape[1], NB); opt = torch.optim.Adam(net.parameters(), 1e-3, weight_decay=1e-4)
    best, state, wait = 1e9, None, 0
    for ep in range(60):
        net.train(); rng.shuffle(trn)
        for b in range(0, len(trn), 64):
            i = trn[b:b + 64]; opt.zero_grad(); ((net(xt[i], ct[i]) - yt[i]) ** 2).mean().backward(); opt.step()
        net.eval()
        with torch.no_grad(): vl = np.mean([((net(xt[va[j:j+256]], ct[va[j:j+256]]) - yt[va[j:j+256]]) ** 2).mean().item() for j in range(0, len(va), 256)])
        if vl < best - 1e-5: best, state, wait = vl, {k: v.clone() for k, v in net.state_dict().items()}, 0
        else:
            wait += 1
            if wait >= 8: break
    net.load_state_dict(state); net.eval(); return net


def pred(net, xt, ct, idx):
    with torch.no_grad(): return np.concatenate([net(xt[idx[j:j+256]], ct[idx[j:j+256]]).numpy() for j in range(0, len(idx), 256)])


t0 = time.time(); xt = torch.tensor(XS); yt = torch.tensor(np.nan_to_num(y_all))
PS = np.full((len(SEEDS), len(G)), np.nan); INS, DEL = [], []
do_insilico = MODE == 'true' and WKB == 500 and TARGET in ('syn_count', 'real')
LINKED = ACTIVE & (X[:, :, 8] > 0)
for f in range(5):
    tr, te = np.isfinite(y_all) & (fold != f), np.flatnonzero(fold == f); ct = ctx_matrix(tr)
    for si, s in enumerate(SEEDS):
        net = train(tr, s, xt, ct, yt); PS[si, te] = pred(net, xt, ct, te)
        if not do_insilico: continue
        rng = np.random.default_rng(10 * f + s); base = PS[si, te]
        cand = te[LINKED[te].sum(1) >= 2]; bpos = np.searchsorted(te, cand)
        empty_ok = np.abs(np.arange(NB) - MID) > 10
        for k in [1, 2, 4, 8]:
            x2 = xt[cand].clone()
            for j, g in enumerate(cand):
                src = rng.choice(np.flatnonzero(LINKED[g]), k, replace=True)
                dst = rng.choice(np.flatnonzero(~ACTIVE[g] & empty_ok), k, replace=False)
                x2[j, dst] = xt[g, src]
            with torch.no_grad(): p2 = net(x2, ct[cand]).numpy()
            INS += [dict(fold=f, seed=s, gene=int(g), k=k, delta=float(a - b)) for g, a, b in zip(cand, p2, base[bpos])]
        for k in [1, 2]:
            x2 = xt[cand].clone()
            for j, g in enumerate(cand):
                x2[j, rng.choice(np.flatnonzero(LINKED[g]), k, replace=False)] = xt[g].median(0).values
            with torch.no_grad(): p2 = net(x2, ct[cand]).numpy()
            DEL += [dict(fold=f, seed=s, gene=int(g), k=k, delta=float(a - b)) for g, a, b in zip(cand, p2, base[bpos])]
    log(f'  fold {f} done ({time.time()-t0:.0f}s)')
ok = np.isfinite(y_all); P = PS.mean(0)
res = dict(target=TARGET, arch=ARCH, mode=MODE, window_kb=WKB, R2=r2(y_all[ok], P[ok]),
           R2_seeds=[r2(y_all[ok], p[ok]) for p in PS], seconds=round(time.time() - t0))
res['R2_seed_sd'] = float(np.std(res['R2_seeds']))
if TARGET != 'real':
    res['r_with_effect'] = float(np.corrcoef(P[ok], eff[ok])[0, 1])
log(json.dumps(res))
pd.DataFrame({'gene_id': G.gene_id, 'pred': P, 'y': y_all}).to_csv(OUT / f'oof_{TAG}.tsv.gz', sep='\t', index=False)
json.dump(res, open(OUT / f'res_{TAG}.json', 'w'))
for nm, L_ in [('insertion', INS), ('deletion', DEL)]:
    if not L_: continue
    D = pd.DataFrame(L_); D.to_csv(OUT / f'insilico_{nm}_{TAG}.tsv.gz', sep='\t', index=False)
    g = D.groupby(['gene', 'k']).delta.mean().unstack()
    for k in g.columns: log(f'in silico {nm} k={k}: mean {g[k].mean():+.4f} (se {g[k].std()/np.sqrt(len(g)):.4f}), share < 0 {(g[k] < 0).mean():.2f}, n {len(g)}')
