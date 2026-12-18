#!/usr/bin/env python3
"""Step 19 - what the viral genome touches in the host nucleus, and whether that matters.

Part A (viral side): do different parts of the HCMV genome contact different parts of the host
genome? Viral 10-kb windows x host 100-kb bins, from the NHDF Hi-C of Rosencrance & Walsh.
Part B (host side): per host gene, viral contact around the TSS vs the gene's response and vs the
resistant / vulnerable groups of step 17, with the compartment as a covariate.

Usage: python 90_viral.py <hic file> <label> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import hicstraw

HIC, LAB, OUT = sys.argv[1], sys.argv[2], pathlib.Path(sys.argv[3])
OUT.mkdir(parents=True, exist_ok=True)
ROOT = pathlib.Path(__file__).resolve().parents[2]
VIR, VRES, HRES = "chrTB40E", 10_000, 100_000
REP = open(OUT / f"report_viral_{LAB}.txt", "w", encoding="utf8")


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


h = hicstraw.HiCFile(HIC)
chroms = {c.name: c.length for c in h.getChromosomes()}
host = [c for c in chroms if c.startswith("chr") and c not in (VIR, "chrEBV", "chrM", "chrY")]
log(f"=== step 19, {LAB} ===")
log(f"viral contig {VIR}: {chroms[VIR]:,} bp -> {chroms[VIR] // VRES + 1} windows of {VRES // 1000} kb")

rows = []
for c in host:
    try:                       # host chromosome first: straw expects the canonical order
        z = h.getMatrixZoomData(c, VIR, "observed", "NONE", "BP", VRES)
        recs = z.getRecords(0, chroms[c], 0, chroms[VIR])
    except Exception as exc:
        log(f"  {c}: {exc}")
        continue
    if not recs:
        continue
    a = np.array([[r.binX, r.binY, r.counts] for r in recs], dtype=float)
    hx, vx = a[:, 0], a[:, 1]
    rows.append(pd.DataFrame(dict(chrom=c, vwin=(vx // VRES).astype(int),
                                  hbin=(hx // HRES).astype(int), n=a[:, 2])))
if not rows:
    log("no host-viral contacts found")
    raise SystemExit
V = pd.concat(rows).groupby(["chrom", "hbin", "vwin"], as_index=False).n.sum()
log(f"host-viral trans contacts: {V.n.sum():,.0f} over {V.hbin.nunique():,} host bins")

# ---- A. do viral windows differ in where they land?
M = V.pivot_table(index=["chrom", "hbin"], columns="vwin", values="n", fill_value=0.0)
tot = M.sum(0)
log("\nA. contacts per viral window (10 kb):")
log(pd.DataFrame(dict(window=tot.index, start_kb=tot.index * VRES // 1000,
                      contacts=tot.values,
                      share=(tot.values / tot.values.sum()).round(4))).to_string(index=False))
Mn = M / M.sum(0)                                   # profile of each viral window over host bins
C = Mn.corr(method="spearman")
iu = np.triu_indices_from(C.values, 1)
log(f"\npairwise Spearman between viral windows' host profiles: median {np.median(C.values[iu]):.3f}, "
    f"min {C.values[iu].min():.3f}, max {C.values[iu].max():.3f}")
C.to_csv(OUT / f"viral_window_profile_corr_{LAB}.tsv", sep="\t")
# split-half reproducibility of a single window's profile for comparison
log("if the median correlation is close to 1, the viral genome behaves as one object")
M.reset_index().to_csv(OUT / f"viral_host_matrix_{LAB}.tsv.gz", sep="\t", index=False)

# ---- B. host side: per-bin viral contact vs genes
hb = V.groupby(["chrom", "hbin"], as_index=False).n.sum().rename(columns={"n": "viral"})
e1f = ROOT / f"step12_hic_polymer/results/hic/e1_100k_{LAB}.tsv.gz"
if e1f.exists():
    E1 = pd.read_csv(e1f, sep="\t")
    E1["hbin"] = E1.start // HRES
    hb = hb.merge(E1[["chr", "hbin", "E1", "cis_cov"]].rename(columns={"chr": "chrom"}),
                  on=["chrom", "hbin"], how="left")
    hb["viral_norm"] = np.log2((hb.viral + 1) / (hb.cis_cov / hb.cis_cov.median() + 0.01))
else:
    log(f"\n(no compartment file {e1f.name}; viral contact left unnormalised)")
    hb["viral_norm"] = np.log2(hb.viral + 1)
hb.to_csv(OUT / f"host_bins_viral_{LAB}.tsv.gz", sep="\t", index=False)

GH = ROOT / "step12_hic_polymer/results/hg38_genes_ens110.tsv.gz"
GRP = ROOT / "step17_gene_groups/results/groups.tsv.gz"
if GH.exists() and GRP.exists():
    H = pd.read_csv(GH, sep="\t")
    G = pd.read_csv(GRP, sep="\t")
    H["key"] = H["gid"].astype(str).str.replace(r"\.\d+$", "", regex=True)
    G["key"] = G.gene_id.str.replace(r"\.\d+$", "", regex=True)
    H = H.rename(columns={"chr": "chrom"})
    D = G.merge(H[["key", "chrom", "tss"]], on="key", how="inner")
    D["hbin"] = D.tss // HRES
    D = D.merge(hb[["chrom", "hbin", "viral", "viral_norm", "E1"]], on=["chrom", "hbin"], how="left")
    D["viral"] = D.viral.fillna(0)
    D["viral_norm"] = D.viral_norm.fillna(D.viral_norm.min())
    log(f"\nB. genes mapped to hg38 bins: {len(D)} (with viral contact: {(D.viral > 0).sum()})")
    log("\nviral contact (log2, normalised) by group within input-size quartile:")
    t = D.groupby(["size_q", "grp"]).viral_norm.median().unstack().round(3)
    log(t.to_string())
    log("\nmedian response (HS68 dRNA) by decile of viral contact:")
    D["vdec"] = pd.qcut(D.viral_norm.rank(method="first"), 10, labels=False) + 1
    log(D.groupby("vdec").agg(dRNA=("dRNA", "median"), n_all=("n_all", "median"),
                              E1=("E1", "median"), n=("dRNA", "size")).round(3).to_string())
    D.to_csv(OUT / f"genes_viral_{LAB}.tsv.gz", sep="\t", index=False)
log("\ndone")
