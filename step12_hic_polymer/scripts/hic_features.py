# Per-sample Hi-C features from a .hic file (NHDF, hg38+TB40E), computed chromosome by chromosome.
#   P(s) at 10 kb (raw and balanced), insulation at 25 kb (diamond 250 kb), E1 at 100 kb, O/E 100 kb cache,
#   host-viral (chrTB40E) trans contacts per 100 kb host bin.
# Usage: python hic_features.py <file.hic> <label>
import sys, os, numpy as np, pandas as pd, hicstraw
f, lab = sys.argv[1], sys.argv[2]
OUT = 'step12_hic_polymer/results/hic/'; CACHE = '_data_local/cache/hic/'
os.makedirs(OUT, exist_ok=True); os.makedirs(CACHE, exist_ok=True)
h = hicstraw.HiCFile(f)
L = {c.name: c.length for c in h.getChromosomes()}
CHR = os.environ['HIC_CHR'].split(',') if os.environ.get('HIC_CHR') else [f'chr{i}' for i in range(1, 23)] + ['chrX']
NORM = os.environ.get('HIC_NORM', 'SCALE')
G = pd.read_csv('step12_hic_polymer/results/hg38_genes_ens110.tsv.gz', sep='\t')
G = G[G.gene_type == 'protein_coding']

def mat(mzd, x1, x2, y1, y2):
    # genomic coords inclusive in straw; returns dense array (rows x, cols y)
    return np.asarray(mzd.getRecordsAsMatrix(int(x1), int(x2), int(y1), int(y2)), dtype=float)

def full(mzd, n, res, B=400):
    M = np.zeros((n, n))
    for a in range(0, n, B):
        for b in range(a, n, B):
            a2, b2 = min(a + B, n), min(b + B, n)
            X = mat(mzd, a * res, (a2 - 1) * res, b * res, (b2 - 1) * res)[:a2 - a, :b2 - b]
            M[a:a + X.shape[0], b:b + X.shape[1]] = X
            if b != a: M[b:b + X.shape[1], a:a + X.shape[0]] = X.T
    M[~np.isfinite(M)] = 0
    return M

def safe_mzd(c1, c2, norm, res):
    try:
        return h.getMatrixZoomData(c1, c2, 'observed', norm, 'BP', res)
    except Exception as e:
        print('  no', norm, c1, c2, res, e, flush=True); return None

# ---------- P(s) at 10 kb and insulation at 25 kb ----------
R1, K = 10000, 1000                     # offsets 0..1000 bins (0..10 Mb)
ps_raw = np.zeros(K + 1); ps_kr = np.zeros(K + 1); ps_pairs = np.zeros(K + 1)
ps_rows = []
ins_rows = []
for c in CHR:
    n = L[c] // R1 + 1
    mr = safe_mzd(c, c, 'NONE', R1); mk = safe_mzd(c, c, NORM, R1)
    cr = np.zeros(K + 1); ck = np.zeros(K + 1); cp = np.zeros(K + 1)
    B = 500
    for a in range(0, n, B):
        b = min(a + B, n)                 # rows a..b-1
        c0, c1 = max(0, a - K), min(n, b + K)   # columns
        Mr = mat(mr, a * R1, (b - 1) * R1, c0 * R1, (c1 - 1) * R1)
        Mk = mat(mk, a * R1, (b - 1) * R1, c0 * R1, (c1 - 1) * R1)
        Mr = Mr[:b - a, :c1 - c0]; Mk = Mk[:b - a, :c1 - c0]
        Mk[~np.isfinite(Mk)] = 0
        if Mr.shape != (b - a, c1 - c0):   # pad if straw trimmed the end
            t = np.zeros((b - a, c1 - c0)); t[:Mr.shape[0], :Mr.shape[1]] = Mr; Mr = t
            t = np.zeros((b - a, c1 - c0)); t[:Mk.shape[0], :Mk.shape[1]] = Mk; Mk = t
        # row valid if raw coverage within +-10 Mb (excluding |d|<=1) > 0 and balanced row has signal
        valid = np.zeros(c1 - c0, bool)
        # validity of columns needs their own coverage; approximate with column sums over these rows + rows themselves
        rowcov = Mr.sum(1) - Mr[np.arange(b - a), np.arange(a - c0, b - c0)]
        if a == 0: vrow_all = {}
        for i in range(b - a): vrow_all[a + i] = rowcov[i] > 0 and Mk[i].sum() > 0
        off = a - c0
        for k in range(0, K + 1):
            if off + k >= Mr.shape[1]: break
            dr = np.diagonal(Mr, offset=off + k); dk = np.diagonal(Mk, offset=off + k)
            cr[k] += dr.sum(); ck[k] += dk.sum()
    vv = np.array([vrow_all.get(i, False) for i in range(n)])
    for k in range(K + 1):
        cp[k] = (vv[:n - k] & vv[k:]).sum() if k < n else 0
    ps_raw += cr; ps_kr += ck; ps_pairs += cp
    for k in range(K + 1): ps_rows.append((c, k, cr[k], ck[k], cp[k]))
    # insulation at 25 kb, diamond w = 10 bins (250 kb)
    R2, W = 25000, 10
    n2 = L[c] // R2 + 1
    m2 = safe_mzd(c, c, NORM, R2)
    ins = np.full(n2, np.nan)
    B2 = 400
    for a in range(0, n2, B2):
        b = min(a + B2, n2); c0, c1 = max(0, a - W), min(n2, b + W)
        M = mat(m2, c0 * R2, (c1 - 1) * R2, c0 * R2, (c1 - 1) * R2)
        t = np.zeros((c1 - c0, c1 - c0)); t[:M.shape[0], :M.shape[1]] = M[:c1 - c0, :c1 - c0]; M = t
        M[~np.isfinite(M)] = 0
        good = M.sum(1) > 0
        for i in range(a, b):
            if i - W < 0 or i + W >= n2: continue
            li = i - c0
            sub = M[li - W:li, li + 1:li + W + 1]
            g = np.outer(good[li - W:li], good[li + 1:li + W + 1])
            if g.sum() < 0.5 * W * W or not good[li]: continue
            ins[i] = sub[g].mean()
    med = np.nanmedian(ins[ins > 0])
    li = np.log2(np.where(ins > 0, ins, np.nan) / med)
    for i in range(n2): ins_rows.append((c, i * R2, li[i]))
    print(lab, c, 'P(s)+ins done', flush=True)

pd.DataFrame(ps_rows, columns=['chr', 'k', 'raw', 'bal', 'pairs']).to_csv(OUT + f'ps_{lab}.tsv.gz', sep='\t', index=False)
pd.DataFrame(ins_rows, columns=['chr', 'start', 'ins']).to_csv(OUT + f'ins25k_{lab}.tsv.gz', sep='\t', index=False)

# ---------- compartments at 100 kb + viral trans contacts ----------
R3 = 100000
CEN = dict(chr1=123.4, chr2=93.9, chr3=90.9, chr4=50.0, chr5=48.8, chr6=59.8, chr7=60.1, chr8=45.2, chr9=43.0, chr10=39.8,
           chr11=53.4, chr12=35.5, chr13=17.7, chr14=17.2, chr15=19.0, chr16=36.8, chr17=25.1, chr18=18.5, chr19=26.2,
           chr20=28.1, chr21=12.0, chr22=15.0, chrX=60.6)
e1_rows = []; oe_store = {}
vir = 'chrTB40E' if 'chrTB40E' in L else None
for c in CHR:
    n = L[c] // R3 + 1
    m = safe_mzd(c, c, NORM, R3)
    M = full(m, n, R3)
    mr = safe_mzd(c, c, 'NONE', R3)
    Mr = full(mr, n, R3)
    cov = Mr.sum(1)
    good = (M.sum(1) > 0) & (cov > 0)
    idx = np.where(good)[0]
    Mg = M[np.ix_(idx, idx)]
    # expected per diagonal (in genomic offset)
    D = np.abs(idx[:, None] - idx[None, :])
    exp = np.bincount(D.ravel(), weights=Mg.ravel()) / np.maximum(np.bincount(D.ravel()), 1)
    OE = Mg / np.where(exp[D] > 0, exp[D], np.nan)
    OE[~np.isfinite(OE)] = 1.0
    np.fill_diagonal(OE, 1.0)
    # E1 per chromosome arm (hg38 centromere midpoints), eigenvector among top 3 chosen by |corr| with gene density
    gd_all = np.bincount((G[G.chr == c].tss // R3).values, minlength=n)[:n]
    E1 = np.full(n, np.nan); rs = []
    LO = np.log2(np.clip(OE, 1e-3, None))
    for arm in (idx < CEN[c] * 1e6 / R3, idx >= CEN[c] * 1e6 / R3):
        if arm.sum() < 20: continue
        C = np.corrcoef(LO[np.ix_(arm, arm)]); C[~np.isfinite(C)] = 0
        w, v = np.linalg.eigh(C)
        gd = gd_all[idx[arm]]
        cand = [v[:, -j] for j in (1, 2, 3)]
        rr = [abs(np.corrcoef(e, gd)[0, 1]) for e in cand]
        if not np.isfinite(rr).any(): continue
        j = int(np.nanargmax(rr)); e = cand[j]
        if np.corrcoef(e, gd)[0, 1] < 0: e = -e
        E1[idx[arm]] = e / np.nanstd(e); rs.append((j + 1, rr[j]))
    r1 = np.mean([r for _, r in rs]) if rs else np.nan; r2 = max([j for j, _ in rs], default=0)
    oe_store[c] = (idx.astype(np.int32), OE.astype(np.float32))
    # viral trans contacts (raw)
    V = np.zeros(n)
    if vir:
        try:
            mv = h.getMatrixZoomData(c, vir, 'observed', 'NONE', 'BP', R3)
            for r in mv.getRecords(0, L[c], 0, L[vir]):
                V[r.binX // R3] += r.counts
        except Exception as e:
            print('viral fail', c, e, flush=True)
    for i in range(n):
        e1_rows.append((c, i * R3, E1[i], cov[i], V[i], r1, r2))
    print(lab, c, 'E1 done; mean|corr(E1,genes)|=%.2f max eigen index=%d viral=%d' % (r1, r2, V.sum()), flush=True)

pd.DataFrame(e1_rows, columns=['chr', 'start', 'E1', 'cis_cov', 'viral', 'r_E1_gd', 'r_E2_gd']).to_csv(OUT + f'e1_100k_{lab}.tsv.gz', sep='\t', index=False)
np.savez_compressed(CACHE + f'oe100k_{lab}.npz', **{f'{c}_idx': oe_store[c][0] for c in CHR}, **{f'{c}_oe': oe_store[c][1] for c in CHR})
# totals
tot = {}
if vir:
    try:
        mv = h.getMatrixZoomData(vir, vir, 'observed', 'NONE', 'BP', 2500000)
        tot['viral_cis'] = sum(r.counts for r in mv.getRecords(0, L[vir], 0, L[vir]))
    except Exception as e:
        tot['viral_cis'] = np.nan
pd.Series(tot).to_csv(OUT + f'totals_{lab}.tsv', sep='\t')
print(lab, 'ALL DONE', flush=True)
