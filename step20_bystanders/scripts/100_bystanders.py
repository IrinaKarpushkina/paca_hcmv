#!/usr/bin/env python3
"""Step 20 - why uninfected cells in an infected culture also carry the landscape-size penalty.

Step 15 found a small penalty in "bystanders": cells of infected conditions whose viral fraction is at
the ambient level. Two readings: a paracrine signal (interferon) reaches them, or they are infected and
we cannot see it yet. The two differ in what the penalty should track. If it is interferon, the penalty
grows with the cell's ISG score at a viral fraction of zero. If it is unseen infection, the penalty
tracks the residual viral UMI instead, and the ISG trend disappears once that is held fixed.

Bystanders are split into terciles of the ISG score and, separately, of the residual viral UMI, and
model 2 is fitted in each group exactly as in steps 15 and 18.

Usage: python 100_bystanders.py <results_dir_from_60_load_qc> <predefined_gene_sets.tsv> <hallmark.gmt> <out_dir>
"""
from __future__ import annotations
import sys, math, pathlib
import numpy as np, pandas as pd, scipy.sparse as sp

RS, GS, GMT, OUT = (pathlib.Path(p) for p in sys.argv[1:5])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_bystanders.txt", "w", encoding="utf8")
COV = ["abc_TEAD1_share_HiChIP", "dT_dist", "dT_prom", "logTPM", "prom_CpG_oe", "log_len",
       "prom_ATAC", "prom_K27", "cls"]
SETS = ["HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE"]
REFBC = "GFP_pBA571-62"


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


def p2(z):
    return 2 * (1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2))))


def ols(y, cols, d):
    d = d[[y] + cols].replace([np.inf, -np.inf], np.nan).dropna()
    Y = d[y].to_numpy(float)
    X = np.column_stack([np.ones(len(d)), d[cols].to_numpy(float)])
    XtXi = np.linalg.pinv(X.T @ X)
    b = XtXi @ X.T @ Y
    e = Y - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    Sx = X * (e / (1 - h))[:, None]
    se = np.sqrt(np.diag(XtXi @ (Sx.T @ Sx) @ XtXi))
    return pd.DataFrame({"b": b, "se": se}, index=["const"] + cols), len(d)


C = pd.read_csv(RS / "cells_qc.tsv.gz", sep="\t")
Gn = pd.read_csv(RS / "genes.tsv.gz", sep="\t")
M = sp.load_npz(RS / "matrix_genes_x_cells.npz").tocsc()

lh = np.log10(C.host_UMI)
med, mad = lh.median(), (lh - lh.median()).abs().median()
mm, mmad = C.mito_frac.median(), (C.mito_frac - C.mito_frac.median()).abs().median()
keep = ((C.number_of_cells == 1) & (C.guide_identity != "*") & C.guide_identity.notna()
        & (lh > med - 3 * 1.4826 * mad) & (C.n_host_genes >= 1000)
        & (C.mito_frac < mm + 3 * 1.4826 * mmad))
C = C[keep].copy()
log(f"cells after QC: {len(C)}")

amb = {g: C[(C.guide_identity == REFBC) & (C.gemgroup == g)].viral_frac.quantile(0.95) for g in [1, 2]}
C["ambient"] = C.viral_frac <= C.gemgroup.map(amb)
C["grp"] = np.where(C.ambient & (C.guide_identity == REFBC), "reference",
                    np.where(C.ambient, "bystander", "infected"))
log(C.grp.value_counts().to_string())

# ---- ISG score per cell: mean of log1p(CPM) over the hallmark interferon sets, host genes only
sym = Gn.symbol.astype(str)
host = ~Gn.viral.to_numpy()
isg = set()
for line in open(GMT):
    f = line.rstrip("\n").split("\t")
    if f[0] in SETS:
        isg |= set(f[2:])
idx = np.flatnonzero(sym.isin(isg).to_numpy() & host)
log(f"\ninterferon genes found in the matrix: {len(idx)} of {len(isg)} in the hallmark sets")

cols = C.index.to_numpy()
hostsum = np.asarray(M[np.flatnonzero(host)][:, cols].sum(0)).ravel()
isgsum = np.asarray(M[idx][:, cols].sum(0)).ravel()
C["isg_frac"] = isgsum / np.maximum(hostsum, 1)
C["isg"] = np.log2(C.isg_frac * 1e4 + 1)
log("\nISG score by group (median):")
log(C.groupby("grp").agg(isg=("isg", "median"), vf=("viral_frac", "median"),
                         viral_UMI=("viral_UMI", "median"), n=("isg", "size")).round(4).to_string())

B = C[C.grp == "bystander"].copy()
R = C[C.grp == "reference"].copy()
log(f"\nbystanders: {len(B)}; Spearman(ISG, viral UMI) among them = "
    f"{B.isg.corr(B.viral_UMI.astype(float), method='spearman'):.3f}")

# ---- groups: terciles of ISG, and terciles of residual viral UMI
B["isg_t"] = pd.qcut(B.isg.rank(method="first"), 3, labels=["low", "mid", "high"]).astype(str)
B["vumi_t"] = pd.qcut(B.viral_UMI.rank(method="first"), 3, labels=["low", "mid", "high"]).astype(str)
# and the cross: ISG terciles among bystanders with the LOWEST viral UMI
B["cell_group"] = "isg_" + B.isg_t
B2 = B[B.vumi_t == "low"].copy()
B2["cell_group"] = "lowvir_isg_" + pd.qcut(B2.isg.rank(method="first"), 3,
                                           labels=["low", "mid", "high"]).astype(str)
B3 = B.copy()
B3["cell_group"] = "vumi_" + B3.vumi_t
ALL = pd.concat([B[["cell_group"]], B2[["cell_group"]], B3[["cell_group"]]])
log("\ncells per group:")
log(ALL.cell_group.value_counts().sort_index().to_string())

Gn["key"] = Gn.id.str.replace(r"\.\d+$", "", regex=True)
S = pd.read_csv(GS, sep="\t")
S["key"] = S.gene_id.str.replace(r"\.\d+$", "", regex=True)


def pb(cells):
    v = np.asarray(M[:, cells].sum(1)).ravel()
    v = np.where(host, v, 0)
    return v / v.sum() * 1e6


CPM = {"reference": pb(R.index.to_numpy())}
for g, sub in ALL.groupby("cell_group"):
    CPM[g] = pb(sub.index.to_numpy())
CPM = pd.DataFrame(CPM)
CPM["key"] = Gn.key
CPM = CPM.groupby("key").sum()
D = S.merge(CPM, left_on="key", right_index=True)
D = D[D.reference >= 10].copy()
log(f"\ngenes with features and >= 10 CPM in the reference: {len(D)}")

rows = []
for g in [c for c in CPM.columns if c != "reference"]:
    D[f"r_{g}"] = np.log2((D[g] + 1) / (D.reference + 1))
    t, n = ols(f"r_{g}", ["ln_all"] + COV, D)
    b, se = t.loc["ln_all"]
    sub = ALL[ALL.cell_group == g]
    cells = B.loc[B.index.intersection(sub.index)] if g.startswith("isg") or g.startswith("vumi") \
        else B2.loc[B2.index.intersection(sub.index)]
    rows.append(dict(group=g, cells=len(sub), n_genes=n, beta_size=b,
                     lo=b - 1.96 * se, hi=b + 1.96 * se, p=p2(b / se),
                     isg=cells.isg.median() if len(cells) else np.nan,
                     viral_UMI=cells.viral_UMI.median() if len(cells) else np.nan,
                     median_response=D[f"r_{g}"].median()))
T = pd.DataFrame(rows).sort_values("group")
T.to_csv(OUT / "penalty_bystanders.tsv", sep="\t", index=False)
log("\nSize penalty among bystanders:")
for r in T.itertuples():
    log(f"  {r.group:20s} cells {r.cells:5d} ISG {r.isg:.3f} viralUMI {r.viral_UMI:.1f} | "
        f"beta ln(1+n) {r.beta_size:+.3f} [{r.lo:+.3f}; {r.hi:+.3f}] p={r.p:.1e} | "
        f"median resp {r.median_response:+.3f}")

log("\nhigh minus low, within each split (genes are shared, so the CI is approximate):")
for pre in ["isg", "vumi", "lowvir_isg"]:
    try:
        l = T[T.group == f"{pre}_low"].iloc[0]
        h = T[T.group == f"{pre}_high"].iloc[0]
    except IndexError:
        continue
    d = h.beta_size - l.beta_size
    se = math.sqrt(((l.hi - l.lo) / 3.92) ** 2 + ((h.hi - h.lo) / 3.92) ** 2)
    log(f"  {pre:12s} low {l.beta_size:+.3f}, high {h.beta_size:+.3f}, "
        f"difference {d:+.3f} [{d - 1.96 * se:+.3f}; {d + 1.96 * se:+.3f}]")

C.to_csv(OUT / "cells_bystanders.tsv.gz", sep="\t", index=False)
log("\ndone")
