#!/usr/bin/env python3
"""Step 22 (plan item 2.1) - which factors besides TEAD1 mark the elements that lose activity.

The paper explains the drop by the loss of TEAD1 on enhancers. Our project says the gene's vulnerability
follows the NUMBER of distal elements, with or without TEAD1. So: is there any other factor whose presence
on an element predicts how much that element loses? ChIP-Atlas has real fibroblast ChIP (hg19) for a useful
panel, YAP1 (TEAD's own partner) and EP300 among them, so this is asked with binding, not motifs.

Two questions per factor:
  1. element level - do elements bound by the factor lose more or less H3K27ac, at matched mock strength,
     GC and TEAD1 status?
  2. gene level - does the landscape-size penalty depend on what fraction of the gene's elements carry it?

Usage: python 120_factors.py <elements.tsv.gz> <genes.tsv.gz> <fibpeaks_dir> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import statsmodels.api as sm

EL, GEN, PK, OUT = (pathlib.Path(p) for p in sys.argv[1:5])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_factors.txt", "w", encoding="utf8")
MINFRAC = 0.5
ECOV = ["activity", "GC_full", "CpG_oe", "log_dist", "TEAD1_peak"]
GCOV = ["prom_GC", "prom_CpG_oe", "logTPM", "log_len", "prom_ATAC", "prom_K27",
        "dT_dist", "dT_prom", "abc_TEAD1_share_HiChIP"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


E = pd.read_csv(EL, sep="\t")
G = pd.read_csv(GEN, sep="\t")
E[["e_chr", "e_rest"]] = E.element_id.str.split(":", expand=True)
E[["e_start", "e_end"]] = E.e_rest.str.split("-", expand=True).astype(int)
U = E[["element_id", "e_chr", "e_start", "e_end"]].drop_duplicates("element_id").reset_index(drop=True)
log("=== step 22, factors besides TEAD1 (fibroblast ChIP, hg19) ===")
log(f"unique elements: {len(U)}; element-gene pairs: {len(E)}")

facs = sorted({p.name.split("_")[0] for p in PK.glob("*_*.bed")})
for A in facs:
    files = sorted(PK.glob(f"{A}_*.bed"))
    cnt = np.zeros(len(U), dtype=int)
    for f in files:
        P = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2],
                        names=["chrom", "start", "end"])
        hit = np.zeros(len(U), dtype=bool)
        for c, sub in P.groupby("chrom"):
            idx = np.flatnonzero(U.e_chr.to_numpy() == c)
            if not len(idx):
                continue
            s, e = np.sort(sub.start.to_numpy()), np.sort(sub.end.to_numpy())
            hit[idx] = (np.searchsorted(s, U.e_end.to_numpy()[idx], "right")
                        > np.searchsorted(e, U.e_start.to_numpy()[idx], "right"))
        cnt += hit
    U[A] = (cnt >= MINFRAC * len(files)).astype(float)
    log(f"  {A:6s} {len(files)} experiments, elements bound: {U[A].mean():.1%}")

D = E.merge(U[["element_id"] + facs], on="element_id", how="left")
D.to_csv(OUT / "elements_factors.tsv.gz", sep="\t", index=False)

log("\n1. element level: Delta H3K27ac against the factor's presence")
log("   (covariates: mock strength, GC, CpG o/e, distance to the TSS, TEAD1 peak)")
rows = []
for A in facs:
    d = D[["dK27", A] + ECOV].replace([np.inf, -np.inf], np.nan).dropna()
    if d[A].sum() < 200 or d[A].mean() > 0.98:
        log(f"   {A:6s} skipped (bound {int(d[A].sum())})")
        continue
    m = sm.OLS(d.dK27.astype(float),
               sm.add_constant(d[[A] + ECOV].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {A:6s} bound {int(d[A].sum()):6d}  effect on Delta H3K27ac {m.params[A]:+.3f} "
        f"[{ci.loc[A, 0]:+.3f}; {ci.loc[A, 1]:+.3f}] p={m.pvalues[A]:.1e}")
    rows.append(dict(factor=A, level="element", n=len(d), bound=int(d[A].sum()),
                     beta=m.params[A], lo=ci.loc[A, 0], hi=ci.loc[A, 1], p=m.pvalues[A]))

log("\n   the same for Delta ATAC:")
for A in facs:
    d = D[["dATAC", A] + ECOV].replace([np.inf, -np.inf], np.nan).dropna()
    if d[A].sum() < 200 or d[A].mean() > 0.98:
        continue
    m = sm.OLS(d.dATAC.astype(float),
               sm.add_constant(d[[A] + ECOV].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {A:6s} {m.params[A]:+.3f} [{ci.loc[A, 0]:+.3f}; {ci.loc[A, 1]:+.3f}] p={m.pvalues[A]:.1e}")
    rows.append(dict(factor=A, level="element_ATAC", n=len(d), bound=int(d[A].sum()),
                     beta=m.params[A], lo=ci.loc[A, 0], hi=ci.loc[A, 1], p=m.pvalues[A]))

log("\n2. gene level: does the penalty depend on the share of elements carrying the factor?")
share = D.groupby("gene_id")[facs].mean().reset_index()
share.columns = ["gene_id"] + [f"share_{a}" for a in facs]
Q = G.merge(share, on="gene_id", how="inner")
Q["ln1n"] = np.log1p(Q.n_all)
log(f"   genes: {len(Q)}")
for y in ["dRNA", "mle_TT_72h"]:
    if y not in Q.columns:
        continue
    log(f"\n   response {y}:")
    for A in facs:
        k = f"share_{A}"
        d = Q[[y, "ln1n", k] + GCOV].replace([np.inf, -np.inf], np.nan).dropna().copy()
        if d[k].std() < 1e-6:
            continue
        d["c_ln"] = d.ln1n - d.ln1n.mean()
        d["z"] = (d[k] - d[k].mean()) / d[k].std()
        d["ix"] = d.c_ln * d.z
        m = sm.OLS(d[y].astype(float), sm.add_constant(
            d[["c_ln", "z", "ix"] + GCOV].astype(float))).fit(cov_type="HC3")
        ci = m.conf_int()
        log(f"     {A:6s} interaction {m.params['ix']:+.3f} "
            f"[{ci.loc['ix', 0]:+.3f}; {ci.loc['ix', 1]:+.3f}] p={m.pvalues['ix']:.1e}   "
            f"main {m.params['z']:+.3f}")
        rows.append(dict(factor=A, level=f"gene_{y}", n=len(d), bound=np.nan,
                         beta=m.params["ix"], lo=ci.loc["ix", 0], hi=ci.loc["ix", 1],
                         p=m.pvalues["ix"]))

log("\n3. the factors that came out, all in one model (are they one signal or several?)")
KEY = [a for a in ["YAP1", "EP300", "CTCF", "TEAD4"] if f"share_{a}" in Q.columns]
log("   correlations between the shares:")
log("   " + Q[[f"share_{a}" for a in KEY]].corr().round(3).to_string().replace("\n", "\n   "))
for y in ["dRNA", "mle_TT_72h"]:
    if y not in Q.columns:
        continue
    cols = [f"share_{a}" for a in KEY]
    d = Q[[y, "ln1n"] + cols + GCOV].replace([np.inf, -np.inf], np.nan).dropna().copy()
    d["c_ln"] = d.ln1n - d.ln1n.mean()
    ix = []
    for a in KEY:
        d[f"z_{a}"] = (d[f"share_{a}"] - d[f"share_{a}"].mean()) / d[f"share_{a}"].std()
        d[f"ix_{a}"] = d.c_ln * d[f"z_{a}"]
        ix.append(f"ix_{a}")
    use = ["c_ln"] + [f"z_{a}" for a in KEY] + ix + GCOV
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[use].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {y} (n={len(d)}), penalty at the mean share {m.params['c_ln']:+.3f}:")
    for a in KEY:
        k = f"ix_{a}"
        log(f"     ln(1+n) x {a:6s} {m.params[k]:+.3f} "
            f"[{ci.loc[k, 0]:+.3f}; {ci.loc[k, 1]:+.3f}] p={m.pvalues[k]:.1e}")

log("\n4. YAP1 against TEAD1: are YAP1-bound elements simply the TEAD1 ones?")
d = D[list(dict.fromkeys(["dK27", "dATAC", "YAP1"] + ECOV))].dropna()
log("   share of elements bound, by TEAD1 status:")
log("   " + d.groupby("TEAD1_peak").YAP1.mean().round(3).to_string().replace("\n", "\n   "))
for sub, lab in [(d[d.TEAD1_peak == 1], "TEAD1+ elements"), (d[d.TEAD1_peak == 0], "TEAD1- elements")]:
    cols = [c for c in ECOV if c != "TEAD1_peak"]
    m = sm.OLS(sub.dK27.astype(float),
               sm.add_constant(sub[["YAP1"] + cols].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"   {lab:16s} n={len(sub):6d}  YAP1 effect on Delta H3K27ac {m.params['YAP1']:+.3f} "
        f"[{ci.loc['YAP1', 0]:+.3f}; {ci.loc['YAP1', 1]:+.3f}] p={m.pvalues['YAP1']:.1e}")

T = pd.DataFrame(rows)
T.to_csv(OUT / "factor_effects.tsv", sep="\t", index=False)
log(f"\nBonferroni over {len(facs)} factors: alpha = {0.05 / max(1, len(facs)):.4f}")
for lev, sub in T.groupby("level"):
    sig = sub[sub.p < 0.05 / max(1, len(facs))].sort_values("beta")
    log(f"  {lev}: {len(sig)} of {len(sub)} -> " +
        ", ".join(f"{r.factor} {r.beta:+.3f}" for r in sig.itertuples()))
Q.to_csv(OUT / "genes_factor_shares.tsv.gz", sep="\t", index=False)
log("\ndone")
