#!/usr/bin/env python3
"""Step 24, C1 of the plan. Replication timing as a control for step 19.

Step 19 found that near the viral genome the landscape-size penalty almost disappears, and
controlled it against the compartment (E1), a pseudo-virus built from host chromosomes, and
expression. It did not control replication timing. If the virus lands in early-replicating
territory, "protection near the virus" could be a property of that territory. This is the one
remaining check that could weaken the project's best new result, so it is better done by us.

Data (checked at UCSC on 2026-12-06): track wgEncodeFsuRepliChip, table
wgEncodeFsuRepliChipImr90WaveSignalRep1 - IMR90, wavelet-smoothed early/late S-phase ratio,
bigWig, ENCODE/FSU release 2. It is hg19; the viral contact is in hg38 (NHDF Hi-C), so the
100-kb bin midpoints are lifted hg38 -> hg19. At this resolution that is safe.

There is no fibroblast LAD track in hg19 - the classic DamID maps are hg18 - so the lamina half
of this control cannot be done honestly and is left as a stated limitation instead.

Usage: python 150_repli_timing.py <step19_results> <cache_dir> <out_dir>
"""
from __future__ import annotations
import sys, pathlib, urllib.request
import numpy as np, pandas as pd
import statsmodels.api as sm

S19, CACHE, OUT = (pathlib.Path(p) for p in sys.argv[1:4])
OUT.mkdir(parents=True, exist_ok=True)
CACHE.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_timing.txt", "w", encoding="utf8")
URL = ("https://hgdownload.soe.ucsc.edu/gbdb/hg19/bbi/"
       "wgEncodeFsuRepliChipImr90WaveSignalRep1.bigWig")
BIN = 100_000


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


log("=== step 24 / C1: replication timing as a control for step 19 ===")
bw_path = CACHE / "ImR90_repliChip_hg19.bigWig"
if not bw_path.exists():
    log(f"downloading {URL}")
    urllib.request.urlretrieve(URL, bw_path)                      # noqa: S310
log(f"bigWig: {bw_path} ({bw_path.stat().st_size / 1e6:.1f} MB)")

import pyBigWig                                                    # noqa: E402
from pyliftover import LiftOver                                    # noqa: E402

bw = pyBigWig.open(str(bw_path))
CHAIN_URL = ("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/"
             "hg38ToHg19.over.chain.gz")
chain = CACHE / "hg38ToHg19.over.chain.gz"
if not chain.exists():                       # pyliftover's own fetch is unreliable here
    urllib.request.urlretrieve(CHAIN_URL, chain)                  # noqa: S310
lo = LiftOver(str(chain))
log(f"chain: {chain} ({chain.stat().st_size / 1e6:.1f} MB)")

B = pd.read_csv(S19 / "host_bins_viral_inf72_r1.tsv.gz", sep="\t")
log(f"host bins (hg38, 100 kb): {len(B)}")

vals, lifted = [], 0
for chrom, hbin in zip(B.chrom.astype(str), B.hbin.astype(int)):
    mid38 = hbin * BIN + BIN // 2
    hit = lo.convert_coordinate(chrom, mid38)
    if not hit:
        vals.append(np.nan)
        continue
    c19, p19 = hit[0][0], hit[0][1]
    lifted += 1
    try:
        s = bw.stats(c19, max(0, p19 - BIN // 2), p19 + BIN // 2, type="mean")[0]
    except (RuntimeError, ValueError):
        s = None
    vals.append(np.nan if s is None else float(s))
B["timing"] = vals
log(f"bins lifted to hg19: {lifted} ({lifted / len(B) * 100:.1f}%); "
    f"with a timing value: {B.timing.notna().sum()} ({B.timing.notna().mean() * 100:.1f}%)")
log(f"timing: median {B.timing.median():.3f}, "
    f"IQR {B.timing.quantile(.25):.3f}..{B.timing.quantile(.75):.3f} "
    "(positive = early replication)")
log(f"Spearman(timing, viral contact) = "
    f"{B.timing.corr(B.viral_norm, method='spearman'):+.3f}")
log(f"Spearman(timing, E1)            = {B.timing.corr(B.E1, method='spearman'):+.3f}")
B.to_csv(OUT / "host_bins_timing.tsv.gz", sep="\t", index=False)

# ------------------------------------------------------------------ the models
G = pd.read_csv(S19 / "genes_viral_inf72_r1.tsv.gz", sep="\t")
Ps = pd.read_csv(S19 / "genes_pseudo_inf72_r1.tsv.gz", sep="\t")
pcol = "pseudo_norm" if "pseudo_norm" in Ps.columns else [
    c for c in Ps.columns if "pseudo" in c][0]
G = G.merge(Ps[["gene_id", pcol]], on="gene_id", how="left")
G = G.merge(B[["chrom", "hbin", "timing"]], on=["chrom", "hbin"], how="left")
G["ln1n"] = np.log1p(G.n_all)
log(f"\ngenes: {len(G)}; with timing: {G.timing.notna().sum()}")


def zs(s: pd.Series) -> pd.Series:
    return (s - s.mean()) / s.std()


def run(y: str, mods: list[str], lab: str):
    d = G[[y, "ln1n"] + mods].replace([np.inf, -np.inf], np.nan).dropna()
    d = d.copy()
    d["c_ln"] = d.ln1n - d.ln1n.mean()
    cols = ["c_ln"]
    for c in mods:
        d["z_" + c] = zs(d[c])
        d["ix_" + c] = d.c_ln * d["z_" + c]
        cols += ["z_" + c, "ix_" + c]
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[cols].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    parts = []
    for c in mods:
        t = "ix_" + c
        parts.append(f"{c} {m.params[t]:+.3f} [{ci.loc[t, 0]:+.3f}; {ci.loc[t, 1]:+.3f}]")
    log(f"   {lab:38s} n={len(d):5d}  penalty {m.params['c_ln']:+.3f}   " + "   ".join(parts))
    return {"response": y, "spec": lab, "n": len(d), "penalty": m.params["c_ln"],
            **{c: m.params["ix_" + c] for c in mods}}


log("\n1. does the viral interaction survive replication timing?")
rows = []
for y in ["dRNA", "mle_TT_72h", "mle_total_72h"]:
    if y not in G.columns:
        continue
    log(f"   {y}:")
    rows.append(run(y, ["viral_norm"], "viral alone"))
    rows.append(run(y, ["timing"], "timing alone"))
    rows.append(run(y, ["viral_norm", "timing"], "viral + timing"))
    rows.append(run(y, ["viral_norm", "timing", "E1", "logTPM", pcol],
                    "viral + timing + E1 + expr + pseudo"))
pd.DataFrame(rows).to_csv(OUT / "timing_models.tsv", sep="\t", index=False, float_format="%.4f")

log("\n2. the penalty by tercile of viral contact, inside terciles of timing")
g = G.dropna(subset=["timing", "viral_norm", "dRNA"]).copy()
g["vt"] = np.digitize(g.viral_norm, g.viral_norm.quantile([1 / 3, 2 / 3]).values)
g["tt"] = np.digitize(g.timing, g.timing.quantile([1 / 3, 2 / 3]).values)
for tt in (0, 1, 2):
    out = []
    for vt in (0, 1, 2):
        s = g[(g.tt == tt) & (g.vt == vt)]
        d = s[["dRNA", "ln1n", "logTPM", "E1"]].replace([np.inf, -np.inf], np.nan).dropna()
        if len(d) < 150:
            out.append("  n/a ")
            continue
        m = sm.OLS(d.dRNA.astype(float),
                   sm.add_constant(d[["ln1n", "logTPM", "E1"]].astype(float))).fit(cov_type="HC3")
        out.append(f"{m.params['ln1n']:+.3f}")
    log(f"   timing tercile {tt} ({'late' if tt == 0 else 'early' if tt == 2 else 'middle'}): "
        + "   ".join(out) + "   (viral terciles, low -> high)")

log("\n3. how to read this")
log("   the viral interaction keeps its size with timing in the model -> step 19 survives the")
log("   last control we have data for. If it collapses, the result was a property of early")
log("   replicating territory and the report has to say so.")
log("\ndone")
