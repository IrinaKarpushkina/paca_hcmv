#!/usr/bin/env python3
"""Step 17.2 - pathway enrichment of resistant vs vulnerable genes within the same input-size class.

Background: all genes analysed in 70_groups.py (same universe), so enrichment is not driven by
"expressed in fibroblasts". Libraries: GO BP, Reactome, Hallmark (Enrichr).
Writes results/enrich_<group>.tsv and results/report_enrich.txt
"""
from __future__ import annotations
import pathlib, sys
import pandas as pd
import gseapy

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
D = pd.read_csv(OUT / "groups.tsv.gz", sep="\t")
LIBS = ["GO_Biological_Process_2023", "Reactome_2022", "MSigDB_Hallmark_2020"]
log = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    log.append(s)


bg = sorted(set(D["gene_name"].dropna().astype(str)))
say(f"background: {len(bg)} genes")
sets = {}
for q in ["Q1", "Q4"]:
    for g in ["resistant", "vulnerable"]:
        s = D[(D.size_q == q) & (D.grp == g)]["gene_name"].dropna().astype(str).tolist()
        sets[f"{q}_{g}"] = sorted(set(s))
        say(f"{q}_{g}: {len(set(s))} genes")

for name, genes in sets.items():
    try:
        e = gseapy.enrichr(gene_list=genes, gene_sets=LIBS, background=bg,
                           outdir=None, no_plot=True).results
    except Exception as exc:                                   # offline or API change
        say(f"{name}: enrichr failed: {exc}")
        continue
    want = ["Gene_set", "Term", "Overlap", "P-value", "Adjusted P-value", "Odds Ratio", "Genes"]
    e = e[[c for c in want if c in e.columns]].sort_values("P-value")
    e.to_csv(OUT / f"enrich_{name}.tsv", sep="\t", index=False)
    sig = e[e["Adjusted P-value"] < 0.10]
    say(f"\n=== {name}: {len(sig)} terms with FDR<0.10")
    show = [c for c in ["Gene_set", "Term", "Overlap", "Adjusted P-value", "Odds Ratio"] if c in e.columns]
    if len(sig):
        say(sig.head(12)[show].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    else:
        say(e.head(8)[show].to_string(index=False, float_format=lambda v: f"{v:.3g}"))

(OUT / "report_enrich.txt").write_text("\n".join(log) + "\n", encoding="utf8")
say("\ndone")
