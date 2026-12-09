#!/usr/bin/env python3
"""Step 17.1 - who resists and who pays: gene groups by landscape size and residual response.

Model 2 (as in step 7) is fitted on HS68 dRNA; the residual (observed - predicted) splits genes
within the SAME input-size class into resistant / as-expected / vulnerable. Groups are then
compared on gene features and on pathway enrichment (run separately, script 71).

Writes: results/groups.tsv.gz, results/group_features.tsv, results/report_groups.txt
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)
G = pd.read_csv(ROOT / "vadim_step13_flexible_models/inputs/genes.tsv.gz", sep="\t")

RESP = {"HS68": "dRNA", "NHDF_TT72": "mle_TT_72h", "NHDF_TT96": "mle_TT_96h",
        "NHDF_tot72": "mle_total_72h", "NHDF_tot96": "mle_total_96h"}
COV = ["dT_dist", "dT_prom", "logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27"]
log = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    log.append(s)


def fit(df: pd.DataFrame, y: str) -> pd.Series:
    """OLS with HC3; returns residuals indexed like df."""
    X = pd.DataFrame({"ln1n": np.log1p(df["n_all"])})
    for c in COV:
        X[c] = df[c]
    X = pd.concat([X, pd.get_dummies(df["cls"], prefix="cls", drop_first=True, dtype=float)], axis=1)
    X = sm.add_constant(X)
    m = sm.OLS(df[y].values, X.values.astype(float)).fit(cov_type="HC3")
    say(f"  {y}: n={len(df)}, R2={m.rsquared:.3f}, beta ln(1+n)={m.params[1]:+.3f} "
        f"[{m.conf_int()[1][0]:+.3f}; {m.conf_int()[1][1]:+.3f}]")
    return pd.Series(df[y].values - m.fittedvalues, index=df.index)


say("=== Step 17.1 gene groups ===")
say(f"input genes: {len(G)}")
D = G[G["n_all"] >= 1].copy()
D = D[D["dRNA"].notna() & D[COV].notna().all(axis=1)].copy()
say(f"genes with >=1 distal element and complete covariates: {len(D)}")

say("\n[1] Model 2 fits")
for name, y in RESP.items():
    sub = D[D[y].notna()]
    if len(sub) < 500:
        say(f"  {y}: skipped (n={len(sub)})")
        continue
    D.loc[sub.index, f"res_{name}"] = fit(sub, y)

# consensus residual across available responses (mean of z-scored residuals)
rc = [c for c in D.columns if c.startswith("res_")]
Z = D[rc].apply(lambda s: (s - s.mean()) / s.std())
D["res_consensus"] = Z.mean(axis=1, skipna=True)
say(f"\nresiduals available: {', '.join(c[4:] for c in rc)}")
say("pairwise Spearman of residuals:")
say(D[rc].corr(method="spearman").round(2).to_string())

# --- groups: size class x residual tertile (within size class) ---
say("\n[2] Groups")
D["size_q"] = pd.qcut(D["l_sum_cc"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
D["n_class"] = pd.cut(D["n_all"], [0, 2, 5, 12, 10 ** 6], labels=["1-2", "3-5", "6-12", "13+"])


def tertile(s: pd.Series) -> pd.Series:
    return pd.qcut(s, 3, labels=["vulnerable", "as_expected", "resistant"])


D["grp"] = pd.Series(["na"] * len(D), index=D.index, dtype=object)
for q, sub in D.groupby("size_q", observed=True):
    D.loc[sub.index, "grp"] = list(tertile(sub["res_consensus"]).astype(str))
D["group"] = D["size_q"].astype(str) + "_" + D["grp"].astype(str)
say(D.groupby(["size_q", "grp"], observed=True).size().unstack().to_string())

# --- feature comparison between resistant and vulnerable inside Q4 and Q1 ---
say("\n[3] Features of resistant vs vulnerable within the same size quartile")
FEAT = ["logTPM", "n_all", "l_sum_cc", "lA_all", "abc_TEAD1_share_HiChIP", "dT_dist", "dT_prom",
        "prom_CpG_oe", "prom_GC", "log_len", "prom_ATAC", "prom_K27", "dprom_ATAC", "dprom_K27",
        "dRNA", "n_distal_win"]
rows = []
for q in ["Q1", "Q4"]:
    a = D[(D.size_q == q) & (D.grp == "resistant")]
    b = D[(D.size_q == q) & (D.grp == "vulnerable")]
    for f in FEAT:
        if f not in D.columns:
            continue
        x, y = a[f].dropna(), b[f].dropna()
        if len(x) < 20 or len(y) < 20:
            continue
        from scipy.stats import mannwhitneyu
        u, p = mannwhitneyu(x, y)
        rows.append(dict(size_q=q, feature=f, resistant_median=x.median(),
                         vulnerable_median=y.median(), diff=x.median() - y.median(),
                         p=p, n_res=len(x), n_vul=len(y)))
F = pd.DataFrame(rows).sort_values(["size_q", "p"])
F.to_csv(OUT / "group_features.tsv", sep="\t", index=False)
say(F.to_string(index=False, float_format=lambda v: f"{v:.3g}"))

keep = ["gene_id", "gene_name", "chr", "gene_tss", "n_all", "n_T", "n_N", "l_sum_cc", "lA_all",
        "logTPM", "cls", "manyAlt", "h1_set", "abc_TEAD1_share_HiChIP", "dT_dist", "dRNA",
        "size_q", "n_class", "grp", "group", "res_consensus"] + rc + list(RESP.values())
D[[c for c in keep if c in D.columns]].to_csv(OUT / "groups.tsv.gz", sep="\t", index=False)
(OUT / "report_groups.txt").write_text("\n".join(log) + "\n", encoding="utf8")
say(f"\nwritten: {OUT/'groups.tsv.gz'}, {OUT/'group_features.tsv'}, {OUT/'report_groups.txt'}")
