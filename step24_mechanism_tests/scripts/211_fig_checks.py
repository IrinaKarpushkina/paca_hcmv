#!/usr/bin/env python3
"""Step 24: a second figure, for the checks rather than the mechanism.

A. A1 - the headline penalty on the authors' shrunk responses and on our own unshrunk MLE, overall
   and inside expression quartiles. The worry was that shrinkage made the slope; it did not.
B. A2 and A3 - the same claims without any regression: matched pairs of genes.
C. D3 - the viral interaction fitted separately on every Hi-C library.
D. B3 - the IE2 "rescue" against the sham control built from a Pol II ChIP track.

Usage: python 211_fig_checks.py <step24_results> <out_png>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S24, PNG = (pathlib.Path(p) for p in sys.argv[1:3])
COV = ["dT_dist", "dT_prom", "logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27",
       "cls", "abc_TEAD1_share_HiChIP"]
GCOV = ["logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27", "dT_dist", "dT_prom",
        "cls", "abc_TEAD1_share_HiChIP"]


def beta(d, y, xs, key):
    s = d[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    if len(s) < 200:
        return np.nan, np.nan, np.nan
    m = sm.OLS(s[y].astype(float), sm.add_constant(s[xs].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    return m.params[key], ci.loc[key, 0], ci.loc[key, 1]


fig, ax = plt.subplots(1, 4, figsize=(21, 5.0))
plt.rcParams.update({"font.size": 11})

# ------------------------------------------------------------------ A
a = ax[0]
G = pd.read_csv(S24 / "genes_with_mle.tsv.gz", sep="\t")
G["ln1n"] = np.log1p(G.n_all)
G["q"] = pd.qcut(G.baseMean.rank(method="first"), 4, labels=False)
groups = [("all genes", G)] + [(f"quartile {q + 1}", G[G.q == q]) for q in range(4)]
for i, (lab, src) in enumerate(groups):
    for j, (y, col, nm) in enumerate([("dRNA", "#7f8c8d", "shrunk LFC of the authors"),
                                      ("dRNA_mle", "#1a5276", "our unshrunk MLE")]):
        b, lo, hi = beta(src, y, ["ln1n"] + COV, "ln1n")
        a.errorbar(i + (j - 0.5) * 0.22, b, yerr=[[b - lo], [hi - b]], fmt="os"[j],
                   color=col, capsize=4, ms=7, lw=2, label=nm if i == 0 else None)
a.axhline(0, color="k", lw=0.8, ls=":")
a.set_xticks(range(len(groups)))
a.set_xticklabels([g[0] for g in groups], rotation=20, ha="right")
a.set_ylabel("beta per ln(1+number of elements)")
a.set_title("A. Shrinkage of the LFC does not create\nthe penalty (A1)", loc="left")
a.legend(fontsize=9, loc="lower left"); a.grid(alpha=0.25, axis="y")

# ------------------------------------------------------------------ B
b = ax[1]
rows = []
P1 = pd.read_csv(S24 / "pairs_matched_activity.tsv.gz", sep="\t")
P2 = pd.read_csv(S24 / "pairs_matched_number.tsv.gz", sep="\t")
P3 = pd.read_csv(S24 / "pairs_concentrated_scattered.tsv.gz", sep="\t")
for src, hi, lo, lab, col in [
        (P1, "hi_", "lo_", "more elements\nat equal activity", "#c0392b"),
        (P2, "hi_", "lo_", "more activity\nat equal number", "#196f3d"),
        (P3, "conc_", "scat_", "landscape in one block,\nnot scattered", "#1a5276")]:
    for y, mk in [("dRNA", "o"), ("mle_TT_72h", "s"), ("mle_total_72h", "^")]:
        ca, cb = f"{hi}{y}", f"{lo}{y}"
        if ca not in src.columns:
            continue
        s = src[[ca, cb]].replace([np.inf, -np.inf], np.nan).dropna()
        d = (s[ca] - s[cb]).values
        ci = stats.bootstrap((d,), np.median, n_resamples=1000,
                             random_state=0).confidence_interval
        rows.append((lab, col, mk, float(np.median(d)), ci.low, ci.high, y))
labs = list(dict.fromkeys(r[0] for r in rows))
for r in rows:
    x = labs.index(r[0]) + {"dRNA": -0.22, "mle_TT_72h": 0.0, "mle_total_72h": 0.22}[r[6]]
    b.errorbar(x, r[3], yerr=[[r[3] - r[4]], [r[5] - r[3]]], fmt=r[2], color=r[1],
               capsize=4, ms=7, lw=2)
b.axhline(0, color="k", lw=0.8)
b.set_xticks(range(len(labs))); b.set_xticklabels(labs, fontsize=9)
b.set_ylabel("median difference within the pair (log2)")
b.set_title("B. The same without regression,\non matched pairs of genes (A2, A3)", loc="left")
b.grid(alpha=0.25, axis="y")
b.text(0.98, 0.03, "circle: HS68, square: TT-seq, triangle: total",
       transform=b.transAxes, ha="right", fontsize=8, color="#555")

# ------------------------------------------------------------------ C
c = ax[2]
R = pd.read_csv(S24 / "interaction_by_library.tsv", sep="\t")
NAMES = {"inf72_r1": "72 h\nRep1", "inf72_r2": "72 h\nRep2",
         "inf96_r1": "96 h\nRep1", "inf96_r2": "96 h\nRep2"}
YS = [("dRNA", "#c0392b", "HS68 RNA"), ("mle_total_72h", "#1a5276", "total 72 h"),
      ("mle_TT_72h", "#2e86c1", "TT-seq 72 h")]
libs = [l for l in NAMES if l in set(R.library)]
for j, (y, col, nm) in enumerate(YS):
    s = R[R.response == y].set_index("library")
    xs = [i + (j - 1) * 0.22 for i, l in enumerate(libs) if l in s.index]
    v = [s.loc[l, "interaction"] for l in libs if l in s.index]
    el = [s.loc[l, "interaction"] - s.loc[l, "lo"] for l in libs if l in s.index]
    eh = [s.loc[l, "hi"] - s.loc[l, "interaction"] for l in libs if l in s.index]
    c.errorbar(xs, v, yerr=[el, eh], fmt="o-", color=col, capsize=4, ms=6, lw=1.5, label=nm)
c.axhline(0, color="k", lw=0.8, ls=":")
c.set_xticks(range(len(libs))); c.set_xticklabels([NAMES[l] for l in libs])
c.set_ylabel("interaction landscape x viral proximity")
c.set_title("C. The same sign in all four\nHi-C libraries (D3)", loc="left")
c.legend(fontsize=9); c.grid(alpha=0.25, axis="y")

# ------------------------------------------------------------------ D
d = ax[3]
M = pd.read_csv(S24 / "genes_IE2.tsv.gz", sep="\t")
M["ln1n"] = np.log1p(M.n_all)
M["i_ie2"] = (M.ln1n - M.ln1n.mean()) * (M.share_IE2 - M.share_IE2.mean())
M["i_sham"] = (M.ln1n - M.ln1n.mean()) * (M.share_sham - M.share_sham.mean())
ysets = [("dRNA", "HS68 RNA"), ("mle_TT_72h", "TT-seq 72 h"), ("mle_total_72h", "total 72 h")]
w = 0.35
for j, (key, col, nm) in enumerate([("i_ie2", "#8e44ad", "IE2 (viral protein)"),
                                    ("i_sham", "#aab7b8", "sham control: Pol II")]):
    v, el, eh = [], [], []
    for y, _ in ysets:
        bb, lo, hi = beta(M, y, ["ln1n", "share_IE2", "i_ie2", "share_sham", "i_sham"] + GCOV, key)
        v.append(bb); el.append(bb - lo); eh.append(hi - bb)
    d.bar(np.arange(3) + (j - 0.5) * w, v, w, yerr=[el, eh], color=col, capsize=3, label=nm)
d.axhline(0, color="k", lw=0.8)
d.set_xticks(range(3)); d.set_xticklabels([y[1] for y in ysets])
d.set_ylabel("interaction with the size of the landscape")
d.set_title("D. The IE2 rescue is made by\na non-viral track (B3)", loc="left")
d.legend(fontsize=9); d.grid(alpha=0.25, axis="y")

fig.tight_layout()
fig.savefig(PNG, dpi=160, bbox_inches="tight")
print("wrote", PNG)
