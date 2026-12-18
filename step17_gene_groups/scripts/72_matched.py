#!/usr/bin/env python3
"""Step 17.3 - sensitivity: are the pathway results driven by expression level?

Groups are rebuilt by splitting the residual into tertiles WITHIN (size quartile x logTPM decile),
so resistant and vulnerable sets are matched on baseline expression by construction.
Then the same enrichment is repeated.
Writes results/groups_matched.tsv.gz, results/enrich_m_<group>.tsv, results/report_matched.txt
"""
from __future__ import annotations
import pathlib
import numpy as np, pandas as pd
import gseapy
from scipy.stats import mannwhitneyu

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
D = pd.read_csv(OUT / "groups.tsv.gz", sep="\t")
LIBS = ["GO_Biological_Process_2023", "Reactome_2022", "MSigDB_Hallmark_2020"]
log = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    log.append(s)


D["tpm_dec"] = pd.qcut(D["logTPM"], 10, labels=False, duplicates="drop")
D["grp_m"] = pd.Series(["na"] * len(D), index=D.index, dtype=object)
for (q, dec), sub in D.groupby(["size_q", "tpm_dec"], observed=True):
    if len(sub) < 9:
        continue
    lab = pd.qcut(sub["res_consensus"], 3, labels=["vulnerable", "as_expected", "resistant"],
                  duplicates="drop")
    D.loc[sub.index, "grp_m"] = list(lab.astype(str))

say("=== Step 17.3 expression-matched groups ===")
say(D.groupby(["size_q", "grp_m"], observed=True).size().unstack().to_string())
say("\nlogTPM medians (should now be nearly equal):")
chk = []
for q in ["Q1", "Q4"]:
    a = D[(D.size_q == q) & (D.grp_m == "resistant")]["logTPM"]
    b = D[(D.size_q == q) & (D.grp_m == "vulnerable")]["logTPM"]
    p = mannwhitneyu(a.dropna(), b.dropna())[1]
    chk.append(dict(size_q=q, resistant=a.median(), vulnerable=b.median(), p=p))
say(pd.DataFrame(chk).to_string(index=False, float_format=lambda v: f"{v:.3g}"))

bg = sorted(set(D["gene_name"].dropna().astype(str)))
for q in ["Q1", "Q4"]:
    for g in ["resistant", "vulnerable"]:
        genes = sorted(set(D[(D.size_q == q) & (D.grp_m == g)]["gene_name"].dropna().astype(str)))
        try:
            e = gseapy.enrichr(gene_list=genes, gene_sets=LIBS, background=bg,
                               outdir=None, no_plot=True).results
        except Exception as exc:
            say(f"{q}_{g}: enrichr failed: {exc}")
            continue
        want = ["Gene_set", "Term", "Overlap", "P-value", "Adjusted P-value", "Odds Ratio", "Genes"]
        e = e[[c for c in want if c in e.columns]].sort_values("P-value")
        e.to_csv(OUT / f"enrich_m_{q}_{g}.tsv", sep="\t", index=False)
        sig = e[e["Adjusted P-value"] < 0.10]
        say(f"\n=== matched {q}_{g}: n={len(genes)}, {len(sig)} terms FDR<0.10")
        show = [c for c in ["Gene_set", "Term", "Adjusted P-value", "Odds Ratio"] if c in e.columns]
        say((sig if len(sig) else e).head(10)[show]
            .to_string(index=False, float_format=lambda v: f"{v:.3g}"))

D.to_csv(OUT / "groups_matched.tsv.gz", sep="\t", index=False)
(OUT / "report_matched.txt").write_text("\n".join(log) + "\n", encoding="utf8")
say("\ndone")
