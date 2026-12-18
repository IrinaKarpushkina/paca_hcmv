#!/usr/bin/env python3
"""Step 17.4 - two axes on the paper's own genes.

For every gene the fitted model 2 is decomposed into:
  c_TEAD  = contribution of TEAD1 loss (distal + promoter terms), centred on the cohort mean
  c_size  = contribution of distal landscape size, ln(1+n), centred on the cohort mean
  c_other = the remaining covariates
  resid   = observed - predicted
so the observed drop of a named gene can be split into "mechanism of the paper" and "our axis".
Reference sets: Hippo/YAP genes from the paper's Supplementary file 13 and the genes it highlights.
Writes results/two_axes_genes.tsv, results/two_axes_sets.tsv, results/report_two_axes.txt
"""
from __future__ import annotations
import pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
G = pd.read_csv(ROOT / "step13_flexible_models/inputs/genes.tsv.gz", sep="\t")
HIPPO = pd.read_csv(ROOT / "step00_paper_reproduction/tables/supp13_hippo_pathway_genes.tsv.gz", sep="\t")
HIGHLIGHT = ["THBS1", "CCN2", "CTGF", "CCN1", "CYR61", "AMOTL2", "ANKRD1", "TEAD1", "YAP1",
             "WWTR1", "LATS1", "LATS2", "SERPINE1", "TGFB2", "WNT5A", "WNT5B", "AXL", "EDN1"]
COV = ["dT_dist", "dT_prom", "logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27"]
log = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    log.append(s)


D = G[(G.n_all >= 1) & G.dRNA.notna() & G[COV].notna().all(axis=1)].copy()
D["ln1n"] = np.log1p(D["n_all"])
num = ["ln1n"] + COV
X = pd.concat([D[num].astype(float),
               pd.get_dummies(D["cls"], prefix="cls", drop_first=True, dtype=float)], axis=1)
X = sm.add_constant(X)
m = sm.OLS(D["dRNA"].values, X.values.astype(float)).fit(cov_type="HC3")
b = pd.Series(m.params, index=X.columns)
say("=== Step 17.4 two axes ===")
say(f"n = {len(D)}, R2 = {m.rsquared:.3f}")
say("coefficients: " + ", ".join(f"{k}={v:+.3f}" for k, v in b.items() if k in num))

Xc = X.copy()
for c in num:                                   # centre so contributions are relative to the mean gene
    Xc[c] = X[c] - X[c].mean()
D["c_size"] = Xc["ln1n"] * b["ln1n"]
D["c_TEAD"] = Xc["dT_dist"] * b["dT_dist"] + Xc["dT_prom"] * b["dT_prom"]
oth = [c for c in num if c not in ("ln1n", "dT_dist", "dT_prom")]
D["c_other"] = sum(Xc[c] * b[c] for c in oth)
D["pred"] = m.fittedvalues
D["resid"] = D["dRNA"].values - m.fittedvalues

say("\n[1] Cohort-wide: how much variance each axis carries (SD of centred contribution)")
say(D[["c_TEAD", "c_size", "c_other"]].std().round(3).to_string())
say("correlation of contributions with observed dRNA:")
say(D[["c_TEAD", "c_size", "c_other"]].corrwith(D["dRNA"]).round(3).to_string())

say("\n[2] Highlighted genes of the paper (log2FC HCMV/UI and its decomposition)")
H = D[D.gene_name.isin(HIGHLIGHT)][
    ["gene_name", "dRNA", "n_all", "abc_TEAD1_share_HiChIP", "dT_dist", "c_TEAD", "c_size",
     "c_other", "pred", "resid"]].sort_values("dRNA")
say(H.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

say("\n[3] Gene sets: mean contribution (log2 units, relative to the mean gene)")
sets = {"all genes": D.index,
        "Hippo pathway (supp13)": D.index[D.gene_name.isin(HIPPO.gene_name.dropna())],
        "Hippo DEG (supp13)": D.index[D.gene_name.isin(
            HIPPO.loc[HIPPO.classification.eq("DEG"), "gene_name"].dropna())],
        "highlighted genes": D.index[D.gene_name.isin(HIGHLIGHT)],
        "top quartile of input": D.index[D.l_sum_cc >= D.l_sum_cc.quantile(.75)],
        "TEAD1 share > 0.5": D.index[D.abc_TEAD1_share_HiChIP > .5]}
rows = []
for name, idx in sets.items():
    s = D.loc[idx]
    rows.append(dict(set=name, n=len(s), dRNA=s.dRNA.mean(), c_TEAD=s.c_TEAD.mean(),
                     c_size=s.c_size.mean(), c_other=s.c_other.mean(), resid=s.resid.mean(),
                     n_all_median=s.n_all.median()))
S = pd.DataFrame(rows)
S.to_csv(OUT / "two_axes_sets.tsv", sep="\t", index=False)
say(S.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

D[["gene_id", "gene_name", "chr", "gene_tss", "n_all", "l_sum_cc", "abc_TEAD1_share_HiChIP",
   "dT_dist", "dT_prom", "dRNA", "pred", "c_TEAD", "c_size", "c_other", "resid"]].to_csv(
    OUT / "two_axes_genes.tsv", sep="\t", index=False)
(OUT / "report_two_axes.txt").write_text("\n".join(log) + "\n", encoding="utf8")
say("\ndone")
