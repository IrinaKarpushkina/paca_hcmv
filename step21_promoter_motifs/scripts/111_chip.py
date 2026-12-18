#!/usr/bin/env python3
"""Step 21b (plan item 4.2) - the same question with real binding instead of motifs.

A motif is not binding. ChIP-Atlas has no GABPA, NRF1, YY1, TWIST1, TCF4 or PRRX1 ChIP in fibroblasts at
all (hg19), so the fibroblast test the plan asked for cannot be run. GABPA and NRF1, however, bind
CpG-island promoters in almost every cell type, so their peaks from other cells are a usable, if
imperfect, stand-in for "this promoter is the kind that such a factor binds". A promoter counts as bound
when it is covered by peaks in at least HALF of the experiments, which removes one-off peaks.

That reasoning does not transfer to TWIST1, TCF4 and PRRX1: those are identity factors whose binding is
cell-type-specific by definition, so nothing is claimed about them here.

Usage: python 111_chip.py <genes_motifs.tsv.gz> <peaks_dir> <out_dir>
"""
from __future__ import annotations
import sys, pathlib, collections
import numpy as np, pandas as pd
import statsmodels.api as sm

GEN, PK, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
REP = open(OUT / "report_chip.txt", "w", encoding="utf8")
UP, DN, MINFRAC = 900, 300, 0.5
COV = ["prom_GC", "prom_CpG_oe", "logTPM", "log_len", "prom_ATAC", "prom_K27",
       "dT_dist", "dT_prom", "abc_TEAD1_share_HiChIP"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


G = pd.read_csv(GEN, sep="\t")
G["p_start"] = np.where(G.strand == "+", G.gene_tss - UP, G.gene_tss - DN)
G["p_end"] = np.where(G.strand == "+", G.gene_tss + DN, G.gene_tss + UP)
log("=== step 21b, real binding from ChIP-Atlas ===")
log(f"genes: {len(G)}; promoter TSS-{UP}..+{DN}; bound = peak in >= {MINFRAC:.0%} of experiments")

for A in ["GABPA", "NRF1", "YY1"]:
    files = sorted(PK.glob(f"{A}_*.bed"))
    if not files:
        log(f"{A}: no peak files")
        continue
    cnt = np.zeros(len(G), dtype=int)
    for f in files:
        P = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2],
                        names=["chrom", "start", "end"])
        hit = np.zeros(len(G), dtype=bool)
        for c, sub in P.groupby("chrom"):
            idx = np.flatnonzero((G.chr.to_numpy() == c))
            if not len(idx):
                continue
            s = np.sort(sub.start.to_numpy())
            e = np.sort(sub.end.to_numpy())
            # a promoter overlaps some peak iff #(peak starts < p_end) > #(peak ends <= p_start)
            ps, pe = G.p_start.to_numpy()[idx], G.p_end.to_numpy()[idx]
            hit[idx] = np.searchsorted(s, pe, "right") > np.searchsorted(e, ps, "right")
        cnt += hit
    G[f"{A}_chip_n"] = cnt
    G[f"{A}_chip"] = (cnt >= MINFRAC * len(files)).astype(float)
    log(f"{A}: {len(files)} experiments, promoters bound in >= half: "
        f"{G[f'{A}_chip'].mean():.1%}; in at least one: {(cnt > 0).mean():.1%}")
    if f"{A}_hit" in G.columns:
        tab = pd.crosstab(G[f"{A}_hit"], G[f"{A}_chip"])
        log(f"   motif vs ChIP:\n{tab.to_string()}")
        both = ((G[f"{A}_hit"] == 1) & (G[f"{A}_chip"] == 1)).sum()
        log(f"   promoters with the motif that are also bound: "
            f"{both}/{int((G[f'{A}_hit'] == 1).sum())} "
            f"({both / max(1, (G[f'{A}_hit'] == 1).sum()):.0%})")

log("\ninteraction with ln(1+n), ChIP binding instead of the motif:")
rows = []
for y in ["dRNA", "mle_TT_72h", "mle_total_72h"]:
    if y not in G.columns:
        continue
    log(f"\n  response {y}:")
    for A in ["GABPA", "NRF1", "YY1"]:
        k = f"{A}_chip"
        if k not in G.columns:
            continue
        d = G[[y, "ln1n", k] + COV].replace([np.inf, -np.inf], np.nan).dropna().copy()
        d["c_ln"] = d.ln1n - d.ln1n.mean()
        d["ix"] = d.c_ln * d[k]
        m = sm.OLS(d[y].astype(float), sm.add_constant(
            d[["c_ln", k, "ix"] + COV].astype(float))).fit(cov_type="HC3")
        ci = m.conf_int()
        log(f"    {A:6s} n={len(d):5d} bound={int(d[k].sum()):5d}  "
            f"interaction {m.params['ix']:+.3f} [{ci.loc['ix', 0]:+.3f}; {ci.loc['ix', 1]:+.3f}] "
            f"p={m.pvalues['ix']:.1e}")
        rows.append(dict(response=y, factor=A, n=len(d), bound=int(d[k].sum()),
                         ix=m.params["ix"], lo=ci.loc["ix", 0], hi=ci.loc["ix", 1],
                         p=m.pvalues["ix"]))

log("\nmotif and binding in one model: which one carries the effect?")
for y in ["dRNA", "mle_TT_72h"]:
    if y not in G.columns:
        continue
    for A in ["GABPA", "NRF1"]:
        if f"{A}_chip" not in G.columns:
            continue
        d = G[[y, "ln1n", f"{A}_hit", f"{A}_chip"] + COV].replace(
            [np.inf, -np.inf], np.nan).dropna().copy()
        d["c_ln"] = d.ln1n - d.ln1n.mean()
        d["ix_m"] = d.c_ln * d[f"{A}_hit"]
        d["ix_c"] = d.c_ln * d[f"{A}_chip"]
        m = sm.OLS(d[y].astype(float), sm.add_constant(
            d[["c_ln", f"{A}_hit", f"{A}_chip", "ix_m", "ix_c"] + COV].astype(float))
        ).fit(cov_type="HC3")
        ci = m.conf_int()
        log(f"  {y} {A}: motif {m.params['ix_m']:+.3f} "
            f"[{ci.loc['ix_m', 0]:+.3f}; {ci.loc['ix_m', 1]:+.3f}]   "
            f"ChIP {m.params['ix_c']:+.3f} [{ci.loc['ix_c', 0]:+.3f}; {ci.loc['ix_c', 1]:+.3f}]")

log("\npenalty by number of factors actually bound (GABPA, NRF1):")
G["n_chip"] = G[[c for c in ["GABPA_chip", "NRF1_chip"] if c in G.columns]].sum(axis=1)
for y in ["dRNA", "mle_TT_72h"]:
    if y not in G.columns:
        continue
    out = []
    for k in [0, 1, 2]:
        d = G[G.n_chip == k][[y, "ln1n"] + COV].replace([np.inf, -np.inf], np.nan).dropna()
        if len(d) < 150:
            out.append(f"{k}: n={len(d)}, too few"); continue
        m = sm.OLS(d[y].astype(float),
                   sm.add_constant(d[["ln1n"] + COV].astype(float))).fit(cov_type="HC3")
        c = m.conf_int().loc["ln1n"]
        out.append(f"{k}: {m.params['ln1n']:+.3f} [{c[0]:+.3f}; {c[1]:+.3f}] (n={len(d)})")
    log(f"  {y}: " + " | ".join(out))

pd.DataFrame(rows).to_csv(OUT / "chip_interactions.tsv", sep="\t", index=False)
G.to_csv(OUT / "genes_motifs_chip.tsv.gz", sep="\t", index=False)
log("\ndone")
