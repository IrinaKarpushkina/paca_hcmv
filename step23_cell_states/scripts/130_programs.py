#!/usr/bin/env python3
"""Step 23. Predefined expression programs across cell states (roadmap step 7).

The roadmap promised Scanpy + AUCell scoring of predefined expression programs across
cell states and infection timepoints. Steps 15, 18 and 20 did the cell-state axis but
only ever scored one thing: the landscape-size penalty (and an interferon score). The
programs themselves were never scored. This closes that.

It runs on the per-group gene responses already written by step 18, so it needs no
expression matrix and no cluster:
  r_<group> = log2( CPM of the group / CPM of the reference ), per gene.

Three questions:
  1. which programs move, and along which axis (viral load, or IE -> late at matched load);
  2. does the fibroblast-identity program collapse together with the landscape penalty,
     before it, or after it;
  3. is there any sign of a stem / progenitor program appearing (Ira's hypothesis).

Usage: python 130_programs.py <step18_results> <hallmark.gmt> <penalty_by_stage.tsv> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd

S18, GMT, PEN, OUT = (pathlib.Path(p) for p in sys.argv[1:5])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_programs.txt", "w", encoding="utf8")

LOADS = [1, 2, 3, 4, 5]
STAGES = ["early", "mid", "late"]

# Ira's hypothesis: do fibroblasts move towards a stem-like state? Canonical
# pluripotency / progenitor markers, to be looked for in the analysed genes.
STEM = ["POU5F1", "NANOG", "SOX2", "LIN28A", "LIN28B", "KLF4", "SALL4", "DNMT3B",
        "ZFP42", "TERT", "MYC", "TDGF1", "DPPA4", "PRDM14", "UTF1", "FOXD3"]

# The fibroblast-identity program, as step 17 found it (top enriched Hallmark terms
# among Q4_vulnerable genes, plus the matching signalling sets).
IDENTITY = ["HALLMARK_UV_RESPONSE_DN", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
            "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_ANGIOGENESIS"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


G = pd.read_csv(S18 / "gene_responses_by_stage.tsv.gz", sep="\t")
G["sym"] = G.gene_name.astype(str)
sets: dict[str, list[str]] = {}
for line in GMT.read_text(encoding="utf8").splitlines():
    f = line.rstrip("\n").split("\t")
    if len(f) > 2:
        sets[f[0]] = f[2:]

groups = ["bystander"] + [f"load{i}_{s}" for i in LOADS for s in STAGES]
rcols = {g: f"r_{g}" for g in groups if f"r_{g}" in G.columns}
log("=== step 23: predefined programs across cell states ===")
log(f"genes analysed: {len(G)}; cell groups with a response: {len(rcols)}")
log(f"Hallmark sets: {len(sets)}")

# per load, the mean of its three stage responses: the load axis with stage averaged out
for i in LOADS:
    cs = [f"r_load{i}_{s}" for s in STAGES if f"r_load{i}_{s}" in G.columns]
    G[f"r_load{i}"] = G[cs].mean(axis=1)
AXIS = ["r_bystander"] + [f"r_load{i}" for i in LOADS]
AXIS_LAB = ["свидетели"] + [f"нагрузка {i}" for i in LOADS]

# ---------------------------------------------------------------- 1. all programs
rows = []
for name, members in sets.items():
    m = G.sym.isin(members)
    n = int(m.sum())
    if n < 15:
        continue
    row = {"program": name.replace("HALLMARK_", ""), "n_genes": n,
           "median_ln_elements": float(G.loc[m, "ln_all"].median()),
           "median_elements": float(np.expm1(G.loc[m, "ln_all"]).median())}
    for c, lab in zip(AXIS, AXIS_LAB):
        row[lab] = float(G.loc[m, c].median())
    rows.append(row)
P = pd.DataFrame(rows).set_index("program")
P.to_csv(OUT / "programs_by_state.tsv", sep="\t", float_format="%.4f")
base = float(G[AXIS[-1]].median())
log(f"\n1. programs on the load axis (median log2 response; all genes at load 5: {base:+.3f})")
log("   the ten that fall most at load 5:")
log("   " + P.sort_values("нагрузка 5").head(10)[
    ["n_genes", "median_elements", "свидетели", "нагрузка 1", "нагрузка 3", "нагрузка 5"]
].round(3).to_string().replace("\n", "\n   "))
log("   the five that fall least / rise:")
log("   " + P.sort_values("нагрузка 5").tail(5)[
    ["n_genes", "median_elements", "свидетели", "нагрузка 1", "нагрузка 3", "нагрузка 5"]
].round(3).to_string().replace("\n", "\n   "))

# ------------------------------------------- 2. landscape size of each program
log("\n2. do the programs that fall have bigger landscapes?")
log(f"   Spearman(median elements, response at load 5) = "
    f"{P.median_elements.corr(P['нагрузка 5'], method='spearman'):+.3f} over {len(P)} programs")
log("   five programs with the largest landscapes:")
log("   " + P.sort_values("median_elements", ascending=False).head(5)[
    ["n_genes", "median_elements", "нагрузка 5"]].round(2).to_string().replace("\n", "\n   "))
log("   five with the smallest:")
log("   " + P.sort_values("median_elements").head(5)[
    ["n_genes", "median_elements", "нагрузка 5"]].round(2).to_string().replace("\n", "\n   "))

# --------------------------------- 3. identity program against the penalty
idm = G.sym.isin({g for s in IDENTITY for g in sets.get(s, [])})
log(f"\n3. fibroblast-identity program ({' + '.join(s.replace('HALLMARK_', '') for s in IDENTITY)}): "
    f"{int(idm.sum())} genes of {len(G)}")
pen = pd.read_csv(PEN, sep="\t")
log(f"   penalty table columns: {list(pen.columns)}")
key, bcol = "group", "beta_size"
comp = []
for i in LOADS:
    for s in STAGES:
        g = f"load{i}_{s}"
        if f"r_{g}" not in G.columns:
            continue
        hit = pen[pen[key].astype(str) == g]
        comp.append({"group": g, "load": i, "stage": s,
                     "identity": float(G.loc[idm, f"r_{g}"].median()),
                     "all_genes": float(G[f"r_{g}"].median()),
                     "penalty": float(hit[bcol].iloc[0]) if len(hit) else np.nan})
C = pd.DataFrame(comp)
C["identity_excess"] = C.identity - C.all_genes
C.to_csv(OUT / "identity_vs_penalty.tsv", sep="\t", index=False, float_format="%.4f")
log("   " + C.round(3).to_string(index=False).replace("\n", "\n   "))
ok = C.dropna(subset=["penalty"])
if len(ok) > 3:
    log(f"   Spearman(penalty, identity excess over all genes) = "
        f"{ok.penalty.corr(ok.identity_excess, method='spearman'):+.3f} over {len(ok)} groups")

log("\n   identity program: IE-dominated vs late cells at matched load")
for i in LOADS:
    a, b = f"r_load{i}_early", f"r_load{i}_late"
    if a in G.columns and b in G.columns:
        log(f"   load {i}: early {G.loc[idm, a].median():+.3f}  late {G.loc[idm, b].median():+.3f}"
            f"   (all genes {G[a].median():+.3f} / {G[b].median():+.3f})")

# ---------------------------------------------------------- 4. stem programs
log("\n4. any sign of a stem / progenitor program? (Ira's hypothesis)")
pres = G[G.sym.isin(STEM)]
log(f"   canonical markers looked for: {len(STEM)}; present among the analysed genes: {len(pres)}"
    f" ({', '.join(sorted(pres.sym)) if len(pres) else 'none'})")
if len(pres):
    log("   " + pres.set_index("sym")[["logTPM"] + AXIS].round(3).to_string().replace("\n", "\n   "))
for s in ["HALLMARK_WNT_BETA_CATENIN_SIGNALING", "HALLMARK_HEDGEHOG_SIGNALING",
          "HALLMARK_NOTCH_SIGNALING", "HALLMARK_MYC_TARGETS_V1", "HALLMARK_E2F_TARGETS"]:
    lab = s.replace("HALLMARK_", "")
    if lab in P.index:
        log(f"   {lab:32s} load1 {P.loc[lab, 'нагрузка 1']:+.3f}  "
            f"load3 {P.loc[lab, 'нагрузка 3']:+.3f}  load5 {P.loc[lab, 'нагрузка 5']:+.3f}")

# ------------------------------------------------- 5. bystanders vs infected
log("\n5. bystanders: is their identity already drifting?")
log(f"   identity program in bystanders {G.loc[idm, 'r_bystander'].median():+.3f} "
    f"vs all genes {G.r_bystander.median():+.3f}")
log(f"   at load 1 (least infected):   identity {G.loc[idm, 'r_load1'].median():+.3f} "
    f"vs all genes {G.r_load1.median():+.3f}")
log("\ndone")
