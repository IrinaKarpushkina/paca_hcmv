# Step 3. Independent NHDF data: QC, DE, agreement with HS68 and transfer of the H1 groups

Vadim Gvozdev, 18 October 2026. This continues steps 1 and 2, the scripts are numbered 20 to 22 after scripts 13 to
19 of those steps.

## Why

The second half of our question asks which expression changes reproduce in independent data, and the plan also had
a limma-voom model of RNA fraction times infection in NHDF compared with the regulatory groups from HS68. So we
check three things. Does the infection response repeat in another fibroblast model? Does the H1 effect transfer to
NHDF, meaning that genes with a small TEAD1 input and a big landscape without TEAD1 fall more at equal TEAD1 loss?
And is the effect visible already in newly made RNA?

## Data

| Set | What | Source |
|---|---|---|
| NHDF TT-seq | 12 siControl libraries, at 96 h mock and infected times A/B times Rep1/2, at 72 h mock and infected times A/B | GSE284780, Rosencrance and Walsh, Nat Commun 2025 |
| NHDF total RNA | 12 paired libraries from the same samples | GSE284781 |
| HS68 48 h DE | eLife 101578 supplementary file 11, DESeq2 with `betaPrior = TRUE` and `lfcThreshold = 1` | Sayeed et al., eLife 2024 |
| KEGG Hippo | supplementary file 13, sheet `hippo_pathway_genes` | same |
| H1 groups | `step02_buffering_model/results/gene_groups_for_H2.tsv.gz`, fixed on 3 October before we looked at NHDF | step 2 |

GSM numbers and the A/B times Rep structure are in `results/step20_nhdf_qc/sample_sheet.tsv`.

## Scripts and how to run

`20_nhdf_count_qc.py` downloads the 24 HTSeq files from GEO if they are missing, builds the matrices and does
library QC, HCMV fraction and PCA. `21_nhdf_de.R` runs DESeq2 with apeglm per fraction and time, the agreement with
HS68, fgsea and limma-voom for fraction times infection. It needs its own R environment from `envs/r_de.yml` with
R 4.4, DESeq2 1.46, limma 3.62 and fgsea 1.32. `22_h2_transfer_nhdf.py` transfers the H1 groups to NHDF with OLS
and HC3 errors, a joint bootstrap over genes and a positive control.

Run them in this order from the repository root, on a cluster with `sbatch` on the `.sbatch` files or directly
with python and Rscript. The R job creates the R environment on the first run. The eLife tables supp11 and supp13
are read from `step00_paper_reproduction/data/geo/`, and if supp11 is missing step 20 downloads it.

## Key decisions

We use only host genes. 170 HCMV genes like `gene-RL1` or `gene-US7` are removed before normalisation, because in
infected libraries they take 31 to 64 % of reads and without removing them all cell genes would shift down. The
studies are not merged, DESeq2 is run separately per fraction and time, with `~ rep + sicontrol + cond` at 96 h and
`~ sicontrol + cond` at 72 h. The DEG criterion is the same as in HS68, `lfcThreshold = 1` and padj < 0.01.

For fgsea ranking there is a catch. In supp11 the `stat` column of HS68 was computed with the threshold and is 0
when |LFC| < 1, so HS68 is ranked by LFC/lfcSE and NHDF by the Wald statistic. In limma-voom the biosample is a
fixed block, TMM is done inside each fraction, we use `voomWithQualityWeights` and robust eBayes, and a model with
`duplicateCorrelation` is the robustness check. In step 22 the contrast is the same as in H1.3 and H1.9, the small
tercile of TEAD1 input with `alt = high` against `alt = none`, and the model is `y ~ manyAlt + dT_dist + dT_prom +
cls`. Main estimates are on the common set of genes measured in all NHDF outputs.

## Results

### QC, step 20

All 24 files came with 61 703 genes each. The HCMV read fraction is 0.31 to 0.64 in infected libraries and at most
0.003 in mock, so the labels are right. In PCA on VST the first component is infection with 75 %. Total RNA 96 h
Rep1 libraries are shallow, 1 to 2 million host reads, and in total RNA the time 72 or 96 h is partly mixed with
batch. The `report.txt` of step 20 has a naive paired LFC that is only for QC, the formal estimates are in step 21.

### Agreement with HS68, step 21

| NHDF | ρ of LFC | same sign for HS68 DEGs | opposite DEGs |
|---|---|---|---|
| total 72 h | 0.77 | 97.7 % | 3 |
| total 96 h | 0.70 | 95.1 % | 2 |
| TT 72 h | 0.57 | 92.1 % | 3 |
| TT 96 h | 0.54 | 90.3 % | 7 |

In fgsea the NES correlation with HS68 is 0.77 to 0.90. The Cordenonsi YAP signature goes down in all five sets with
NES ≈ −2.4, KEGG Hippo too with about −1.6. EMT and TNFα/NF-κB fall and E2F goes up. TEAD targets TEAD1, CTGF, CYR61
and AXL fall also in TT, so already at the level of synthesis. At 96 h limma finds 3 871 genes where TT and total
respond differently, adjP < 0.05, and the duplicateCorrelation model agrees with ρ = 0.93, the difference of DESeq2
LFCs with ρ = 0.96. At 72 h there are only 2 residual degrees of freedom, so that result is just exploratory.

### Transfer of the H1 groups, step 22

In the small tercile there are 245 `smallTEAD1_manyAlt` genes against 817 genes with only TEAD1. The M2 coefficient
with 95 % bootstrap CI is:

| Outcome | Effect |
|---|---|
| HS68 48 h | −0.27 [−0.41; −0.14] |
| NHDF total 72 h | −0.16 [−0.30; −0.03] |
| NHDF total 96 h | −0.24 [−0.39; −0.09] |
| NHDF TT 72 h | −0.16 [−0.29; −0.04] |
| NHDF TT 96 h | −0.11 [−0.25; +0.02] |
| TT minus total, 96 h | +0.11 [+0.02; +0.19] |

On HS68 the model gives −0.29 for M1 and −0.25 for M2, the same as H1.3 and H1.9, so the model is fine. The effect
transfers. In total RNA it grows from 72 to 96 h by −0.08 [−0.14; −0.01]. At 72 h TT equals total, so the difference
is there already in RNA labelled for one hour, and by 96 h total goes further than TT, which adds an accumulation
component. The positive control class of EMT, adhesion and NF-κB falls by about −1 log2 in all sets.

## Limitations

Chromatin features come from HS68, TEAD1 and chromatin were not measured in NHDF, so what transfers is an association
and not the mechanism. D = LFC_TT − LFC_total is a difference of relative responses of the fractions, it is not RNA
stability and not an absolute synthesis rate. At 72 h there are only 2 library pairs per condition. About 90 genes
that switch on from zero at 72 h are shrunk to zero by apeglm, this does not affect the correlations because ρ on the
unshrunk LFC is the same.

## Files

`results/step20_nhdf_qc/` has the count matrices with HCMV genes included, library QC, PCA and figures.
`results/step21_nhdf_de/` has the DESeq2 and limma tables, `consistency_vs_HS68.tsv`, the `fgsea_*.tsv` files,
`tead_targets_snapshot.tsv`, figures and `sessionInfo.txt`. `results/step22_h2_nhdf/` has the estimates, the bootstrap,
medians per stratum, the positive control and `fig_h2_transfer.png`.
