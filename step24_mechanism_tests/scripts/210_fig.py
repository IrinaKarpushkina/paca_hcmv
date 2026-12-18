#!/usr/bin/env python3
"""Step 24: one figure for the three results that change what the report says.

A. The dissociation found by B1 and B2. Physical contact with the gene and polymerase on the
   element react to the virus in opposite ways once the element is far from its gene: contact is
   preserved only near the virus and lost beyond ~127 kb, while polymerase is preserved at every
   distance. Both panels are the same coefficient - the effect of viral contact inside a distance
   bin - so they can be read side by side.
B. B2 at the gene level: the landscape penalty on nascent polymerase, split into initiation
   (pause), elongation (body) and the pausing index, for the 96 h pair, the 4 h pair and the
   technical null of two uninfected libraries.
C. D4: TT-seq minus total RNA against the size of the landscape, by decile.

Usage: python 210_fig.py <step19_results> <step24_results> <out_png>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S19, S24, PNG = (pathlib.Path(p) for p in sys.argv[1:4])
ECOV = ["activity", "GC_full", "CpG_oe", "E1"]
GCOV = ["logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27", "dT_dist", "dT_prom",
        "cls", "abc_TEAD1_share_HiChIP"]
LABS = ["<20 kb", "20–50 kb", "50–150 kb", ">150 kb"]


def coef(d, y, xs, key):
    s = d[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    if len(s) < 200:
        return np.nan, np.nan, np.nan
    m = sm.OLS(s[y].astype(float), sm.add_constant(s[xs].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    return m.params[key], ci.loc[key, 0], ci.loc[key, 1]


E19 = pd.read_csv(S19 / "elements_viral_inf72_r1.tsv.gz", sep="\t")
E19["c_v"] = E19.viral_norm - E19.viral_norm.mean()
E19["dbin"] = np.digitize(10 ** E19.log_dist, [2e4, 5e4, 1.5e5])
EP = pd.read_csv(S24 / "proseq_elements.tsv.gz", sep="\t")
EP["c_v"] = EP.viral_norm - EP.viral_norm.mean()
EP["dbin"] = np.digitize(10 ** EP.log_dist, [2e4, 5e4, 1.5e5])
G = pd.read_csv(S24 / "proseq_genes.tsv.gz", sep="\t")
P = pd.read_csv(S19 / "promoters_viral_inf72_r1.tsv.gz", sep="\t")
P["ln1n"] = np.log1p(P.n_all)
P["D_72h"] = P.mle_TT_72h - P.mle_total_72h
P["D_96h"] = P.mle_TT_96h - P.mle_total_96h

fig, ax = plt.subplots(1, 3, figsize=(16.5, 5.0))
plt.rcParams.update({"font.size": 11})

# ---------------------------------------------------------------- A
a = ax[0]
series = [("contact with the gene (Hi-C)", E19, "dC", "#c0392b", "o"),
          ("polymerase on the element (PRO-seq)", EP, "del_Towne_96h", "#2471a3", "s")]
for lab, d, y, col, mk in series:
    xs, ys, lo, hi = [], [], [], []
    for b in range(4):
        c, l, h = coef(d[d.dbin == b], y, ["c_v"] + ECOV, "c_v")
        xs.append(b); ys.append(c); lo.append(c - l); hi.append(h - c)
    a.errorbar(np.array(xs) + (0.07 if mk == "s" else -0.07), ys, yerr=[lo, hi], fmt=mk + "-",
               color=col, capsize=4, lw=2, ms=7, label=lab)
a.axhline(0, color="k", lw=0.8, ls=":")
a.set_xticks(range(4)); a.set_xticklabels(LABS)
a.set_xlabel("distance from the element to its gene")
a.set_ylabel("effect of viral proximity (per 1 SD of contact)")
a.set_title("A. The virus keeps the element active\nbut detaches the far ones from the gene", loc="left")
a.legend(fontsize=9, loc="lower left"); a.grid(alpha=0.25)

# ---------------------------------------------------------------- B
b = ax[1]
pairs = [("Towne_96h", "96 h", "#1a5276"), ("TB40E_4h", "4 h", "#7fb3d5"),
         ("mockVmock", "technical null", "#aab7b8")]
kinds = [("dpause", "initiation\n(pause)"), ("dbody", "elongation\n(gene body)"),
         ("dindex", "pausing index\n(pause − body)")]
w = 0.26
for i, (nm, lab, col) in enumerate(pairs):
    v, el, eh = [], [], []
    for pref, _ in kinds:
        c, l, h = coef(G, f"{pref}_{nm}", ["ln1n"] + GCOV, "ln1n")
        v.append(c); el.append(c - l); eh.append(h - c)
    b.bar(np.arange(3) + (i - 1) * w, v, w, yerr=[el, eh], color=col, capsize=3, label=lab)
b.axhline(0, color="k", lw=0.8)
b.set_xticks(range(3)); b.set_xticklabels([k[1] for k in kinds])
b.set_ylabel("slope per ln(1+number of elements)")
b.set_title("B. The landscape penalty hits the release\nof polymerase, not its loading", loc="left")
b.legend(fontsize=9); b.grid(alpha=0.25, axis="y")

# ---------------------------------------------------------------- C
c = ax[2]
for h, col, mk in (("72h", "#196f3d", "o"), ("96h", "#7dcea0", "s")):
    d = P[[f"D_{h}", "n_all", "ln1n"]].dropna().copy()
    d["dec"] = pd.qcut(d.ln1n.rank(method="first"), 10, labels=False)
    g = d.groupby("dec").agg(n=("n_all", "median"), D=(f"D_{h}", "median"))
    c.plot(range(10), g.D, mk + "-", color=col, lw=2, ms=6, label=f"{h[:2]} h")
    for x, (_, r) in zip(range(10), g.iterrows()):
        if x in (0, 4, 9) and h == "72h":
            c.annotate(f"{int(r.n)} el.", (x, r.D), textcoords="offset points",
                       xytext=(0, -16), ha="center", fontsize=8, color="#196f3d")
c.axhline(0, color="k", lw=0.8, ls=":")
c.set_xticks(range(10)); c.set_xticklabels([str(i + 1) for i in range(10)])
c.set_xlabel("decile of the number of distal elements")
c.set_ylabel("TT-seq − total RNA (log2)")
c.set_title("C. The bigger the landscape, the more synthesis\nfalls relative to the standing pool", loc="left")
c.legend(fontsize=9); c.grid(alpha=0.25)

fig.tight_layout()
fig.savefig(PNG, dpi=160, bbox_inches="tight")
print("wrote", PNG)
