#!/usr/bin/env python3
"""Step 18 - does the landscape-size penalty appear before viral DNA replication?

Idea. Late (gamma) HCMV genes are expressed only after viral DNA replication, immediate-early (IE) genes
before it. So the ratio late/IE in a single cell is a proxy for how far the infection has progressed,
independent of how much viral RNA there is in total. If the penalty is already present in cells that
express IE genes but almost no late genes, it cannot be caused by the replicated viral genome acting as
a sink for coactivators; if it appears only together with late genes, replication is implicated.

Design follows step 15 (same QC, same reference and bystander definition, same model 2), adding the stage
split within matched viral-load bins.
Usage: python 80_stage.py <results_dir_from_60_load_qc> <predefined_gene_sets.tsv> <out_dir>
"""
from __future__ import annotations
import sys, math, pathlib
import numpy as np, pandas as pd, scipy.sparse as sp

RS, GS, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / ("report_%s.txt" % (sys.argv[4] if len(sys.argv) > 4 else "stage")), "w", encoding="utf8")

IE = ["UL123", "UL122", "US3"]                      # immediate-early
EARLY = ["UL54", "UL57", "UL112", "UL105", "UL84", "UL37", "UL38"]
LATE = ["UL99", "UL32", "UL94", "UL86", "UL80", "UL75", "UL55", "UL115", "UL100"]
COV = ["abc_TEAD1_share_HiChIP", "dT_dist", "dT_prom", "logTPM", "prom_CpG_oe", "log_len",
       "prom_ATAC", "prom_K27", "cls"]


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

# ---- QC exactly as in step 15
lh = np.log10(C.host_UMI)
med, mad = lh.median(), (lh - lh.median()).abs().median()
mm, mmad = C.mito_frac.median(), (C.mito_frac - C.mito_frac.median()).abs().median()
keep = ((C.number_of_cells == 1) & (C.guide_identity != "*") & C.guide_identity.notna()
        & (lh > med - 3 * 1.4826 * mad) & (C.n_host_genes >= 1000)
        & (C.mito_frac < mm + 3 * 1.4826 * mmad))
C = C[keep].copy()
log(f"cells after QC: {len(C)} of {len(keep)}")

# ---- per-cell kinetic-class counts
def cls_idx(names):
    pat = "|".join(rf"\({n}\)" for n in names)
    m = Gn.id.astype(str).str.contains(pat, regex=True) & Gn.viral.to_numpy()
    return np.flatnonzero(m.to_numpy()), Gn.loc[m, "id"].tolist()


for nm, lst in [("IE", IE), ("E", EARLY), ("L", LATE)]:
    idx, ids = cls_idx(lst)
    v = np.asarray(M[idx][:, C.index.to_numpy()].sum(0)).ravel()
    C[f"umi_{nm}"] = v
    log(f"{nm}: {len(ids)} features -> {', '.join(ids)}")

C["stage"] = np.log2((C.umi_L + 1) / (C.umi_IE + 1))
C["late_frac"] = C.umi_L / np.maximum(C.viral_UMI, 1)
C["ie_frac"] = C.umi_IE / np.maximum(C.viral_UMI, 1)
SPLIT = sys.argv[4] if len(sys.argv) > 4 else "stage"      # stage | ie_frac
log(f"split variable: {SPLIT}")

# ---- load classes as in step 15
REFBC = "GFP_pBA571-62"
amb = {g: C[(C.guide_identity == REFBC) & (C.gemgroup == g)].viral_frac.quantile(0.95) for g in [1, 2]}
C["ambient"] = C.viral_frac <= C.gemgroup.map(amb)
C["grp"] = np.where(C.ambient & (C.guide_identity == REFBC), "reference",
                    np.where(C.ambient, "bystander", "infected"))
inf = C.grp == "infected"
C.loc[inf, "load_bin"] = (pd.qcut(C.loc[inf, "viral_frac"], 5, labels=False) + 1)
log("\nviral load bins and stage within them:")
log(C[inf].groupby("load_bin").agg(cells=("stage", "size"), vf=("viral_frac", "median"),
                                   late_frac=("late_frac", "median"), stage=("stage", "median"),
                                   umi_IE=("umi_IE", "median"), umi_L=("umi_L", "median"))
    .round(3).to_string())

# stage terciles WITHIN each load bin (so load is matched)
C["stage_t"] = pd.Series(["na"] * len(C), index=C.index, dtype=object)
for b, sub in C[inf].groupby("load_bin"):
    lab = pd.qcut(sub[SPLIT], 3, labels=["low", "mid", "high"], duplicates="drop")
    C.loc[sub.index, "stage_t"] = list(lab.astype(str))
C["cell_group"] = np.where(inf, "load" + C.load_bin.astype("Int64").astype(str) + "_" + C.stage_t,
                           C.grp)
log("\ncells per (load bin x stage tercile):")
log(C[inf].groupby(["load_bin", "stage_t"]).size().unstack().to_string())
log("\nmedian viral fraction per cell group (should be matched within a load bin):")
log(C[inf].groupby(["load_bin", "stage_t"]).viral_frac.median().unstack().round(4).to_string())

# ---- pseudobulk on host genes
host = ~Gn.viral.to_numpy()
Gn["key"] = Gn.id.str.replace(r"\.\d+$", "", regex=True)
S = pd.read_csv(GS, sep="\t")
S["key"] = S.gene_id.str.replace(r"\.\d+$", "", regex=True)


def pb(cells):
    v = np.asarray(M[:, cells].sum(1)).ravel()
    v = np.where(host, v, 0)
    return v / v.sum() * 1e6


groups = ["reference", "bystander"] + sorted(set(C.loc[inf, "cell_group"]))
CPM = pd.DataFrame({g: pb(C.index.to_numpy()[(C.cell_group == g).to_numpy()]) for g in groups})
CPM["key"] = Gn.key
CPM = CPM.groupby("key").sum()
D = S.merge(CPM, left_on="key", right_index=True)
D = D[D.reference >= 10].copy()
log(f"\ngenes with landscape features and >= 10 CPM in the reference: {len(D)}")
for g in groups[1:]:
    D[f"r_{g}"] = np.log2((D[g] + 1) / (D.reference + 1))

rows = []
for g in groups[1:]:
    t, n = ols(f"r_{g}", ["ln_all"] + COV, D)
    b, se = t.loc["ln_all"]
    cells = int((C.cell_group == g).sum())
    rows.append(dict(group=g, cells=cells, n_genes=n, beta_size=b, lo=b - 1.96 * se,
                     hi=b + 1.96 * se, p=p2(b / se),
                     vf_median=C.loc[C.cell_group == g, "viral_frac"].median(),
                     late_frac=C.loc[C.cell_group == g, "late_frac"].median(),
                     stage=C.loc[C.cell_group == g, "stage"].median(),
                     median_response=D[f"r_{g}"].median()))
T = pd.DataFrame(rows)
T.to_csv(OUT / f"penalty_by_{SPLIT}.tsv", sep="\t", index=False)
log("\nSize penalty by (viral load x stage):")
for r in T.itertuples():
    log(f"  {r.group:18s} cells {r.cells:5d} vf {r.vf_median:.3f} late_frac {r.late_frac:.3f} "
        f"stage {r.stage:+.2f} | beta ln(1+n) {r.beta_size:+.3f} [{r.lo:+.3f}; {r.hi:+.3f}] p={r.p:.1e} "
        f"| median resp {r.median_response:+.3f}")

log(f"\nWithin each load bin: beta(high {SPLIT}) - beta(low {SPLIT})")
for b in sorted(C.loc[inf, "load_bin"].dropna().unique()):
    try:
        e = T[T.group == f"load{int(b)}_low"].iloc[0]
        l = T[T.group == f"load{int(b)}_high"].iloc[0]
    except IndexError:
        continue
    d = l.beta_size - e.beta_size
    sed = math.sqrt(((e.hi - e.lo) / 3.92) ** 2 + ((l.hi - l.lo) / 3.92) ** 2)
    log(f"  load bin {int(b)}: low {e.beta_size:+.3f}, high {l.beta_size:+.3f}, "
        f"difference {d:+.3f} [{d - 1.96 * sed:+.3f}; {d + 1.96 * sed:+.3f}] (genes are shared, so the CI is approximate)")

C.to_csv(OUT / f"cells_{SPLIT}.tsv.gz", sep="\t", index=False)
D.to_csv(OUT / f"gene_responses_by_{SPLIT}.tsv.gz", sep="\t", index=False)
log("\ndone")
