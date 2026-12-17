# Step 5. The TWIST and E-box enhancer program, checks and pictures, H1.8 V1

Vadim Gvozdev, 18 October 2026. Continues step 4 with script 25. This was computed locally on a copy of the repo.
HS68 bigWigs from GEO GSE254741, hg19.2bit and refGene sit in `_data_local/` and are not in git.

## What we tested

Step 4 showed that elements without TEAD1 that lose activity far from TEAD are enriched for TWIST and E-box bHLH
motifs, and that TWIST1, TWIST2, TCF4, PRRX1 and CEBPD themselves drop during infection. To call this a mechanism we
wrote four predictions that could fail.

| # | Prediction | Test | Outcome |
|---|---|---|---|
| T1 | elements are really bound by TWIST and E proteins | public ChIP-seq in ChIP-Atlas | **not done** here, later found that no such data exist |
| T2 | the E-box effect does not depend on TEAD | element level model with motifs, TEAD1 loss nearby and in the hub, GC and CpG, baseline signals | **confirmed** |
| T3 | the program shows up in gene expression | share of gene input from E-box elements without TEAD1 against ΔRNA at equal TEAD1 loss | **rejected**, the sign is opposite |
| T4a | TWIST is not a TEAD target, otherwise it is a cascade | TEAD1 loss at the loci of the factors themselves | **rejected, it is a cascade** |

## Results

Motifs were scanned at the element centre ±150 bp with HOMER thresholds. The TEAD motif is found in 30 % of TEAD1
elements against 9 % of others, so the scan works. TWIST E-box is in 3 %, TCF4 E-box in 31 to 33 % and AP-1 in 38 to
46 %.

For T2, files `T2_motif_models.tsv` and `fig_T2_motif_effects.png`, the effect on `dAct` in log2FC is adjusted for
GC and CpG, baseline openness, acetylation and CTCF:

| Motif | without TEAD1 | plus TEAD1 loss nearby and in hub | far from TEAD | inside TEAD1 elements, plus their TEAD1 loss |
|---|---|---|---|---|
| TWIST E-box | −0.16 | −0.16 | −0.17 | −0.12 |
| TCF4 E-box | −0.10 | −0.10 | −0.10 | −0.07 |
| C/EBP | −0.16 | −0.16 | −0.16 | −0.09 |
| AP-1 | **+0.22** | +0.22 | +0.20 | +0.17 |

All p are below 1e-8. The effects do not move when TEAD1 loss is added and they are there even inside TEAD1
elements. So the E-box and C/EBP program acts on top of the TEAD loss, and AP-1 protects.

For the mean profiles in `fig_profiles_Ebox_AP1_TEAD1.png` the groups are defined by motif and not by outcome, and we
used raw bigWigs. We compared elements without TEAD1 far from TEAD, 174 with TWIST E-box against 174 GC matched with
AP-1.

| Group | ATAC, log2 HCMV/mock | H3K27ac, log2 HCMV/mock |
|---|---|---|
| TWIST E-box | −0.43 | −0.41 |
| AP-1 | +0.05 | −0.48 |
| TEAD1 elements with strong TEAD1 loss, control | −0.85 | −1.08 |

What separates the groups is accessibility. The bound factor leaves E-box elements while AP-1 elements stay open, and
H3K27ac drops everywhere.

For T3, `T3_gene_models.tsv`, the more input a gene gets from E-box elements without TEAD1, the **weaker** and not
stronger its RNA falls in HS68, β = +0.58 [0.11; 1.05], and +0.51 with class adjustment. In NHDF the effect is not
significant, +0.27 to +0.39. AP-1 input does nothing in HS68 and goes with a stronger drop in NHDF TT-seq, −0.22. So
the drop of E-box enhancers does not explain the drop of their genes. The idea of a TWIST program as a separate cause
of expression loss is rejected, the program is seen in chromatin but not in gene output.

For T4a, `T4a_tf_loci_TEAD1.tsv` and `fig_track_TWIST2.png`:

| Gene | ΔRNA HS68 | share of distal input from TEAD1 | min ΔTEAD1 of linked elements |
|---|---|---|---|
| TWIST1 | −0.65 | 0.83 | −2.58 |
| TWIST2 | −2.76 | 0.66 | −2.70 |
| PRRX1 | −2.18 | 0.84 | −2.42 |
| TCF4 | −2.41 | 0.82 | −2.97 |
| TCF12 | −1.69 | 0.93 | −2.79 |
| CTGF, classic target for comparison | −2.66 | 0.90 | −2.05 |
| CYR61, classic target for comparison | −3.41 | 0.94 | −2.68 |

The genes of the program itself are regulated through TEAD1 as strongly as classic YAP and TEAD targets and they lose
TEAD1 during infection. On the TWIST2 track the TEAD1 peaks in the locus disappear and TWIST2 RNA almost vanishes. So
the second hit is most likely not independent but a second wave of the same pathway, TEAD1 to TWIST, PRRX1 and TCF4
and then to E-box enhancers.

## Overall conclusion for H1.8

Elements without TEAD1 lose activity during infection in two ways, and both go back to TEAD1 loss. Directly, the loss
spreads locally to neighbours and the hub as in step 4. And indirectly, TEAD1 keeps up the expression of the
mesenchymal factors TWIST1, TWIST2, PRRX1 and TCF4, their level drops and the E-box enhancers lose accessibility.
AP-1 enhancers stay stable. So the alternative landscape is not an independent reserve but a second tier of the same
TEAD dependent network, which explains why it does not make up for the TEAD1 loss.

Still, the drop of E-box enhancers does **not** turn into a stronger drop of their genes in T3. So the stronger drop of
the H1 genes with small TEAD1 input and a big alternative landscape is not explained by this program and stays open.
These genes also have only a small TWIST input share, 0.026.

## Limitations

A motif is not binding and T1 with public TWIST1 or TCF4 ChIP-seq was not done. The cascade is inferred from
correlation, TEAD1 loss at the TWIST loci and the drop of their RNA, and not from a perturbation. The order of events
in time was not checked here. Element changes are the authors DiffBind LFC, the GC dependence is in the covariates but
some may be left. The single locus example of E-box against AP-1 in `fig_track_Ebox_vs_AP1.png` is weak because such
elements are not bright one by one, so for this comparison we rely on the mean profile.

## How to run

```bash
python step05_ebox_program/scripts/25_ebox_program.py motifs     # then models, genes, profiles, tracks
```

It needs pandas, statsmodels, pyBigWig, twobitreader and matplotlib from the project environment and HOMER v5.1. Data
in `_data_local/bw/` are 12 ATAC, H3K27ac and TEAD1 bigWigs and 8 RNA bigWigs of HS68 from GSE254741, plus `hg19.2bit`
and `refGene.txt.gz` from UCSC. `make data` downloads all of them.

## Files in `results/`

`report.txt`, `T2_motif_models.tsv`, `T3_gene_models.tsv`, `T4a_tf_loci_TEAD1.tsv`, `profiles_summary.tsv`,
`gene_motif_shares.tsv.gz` and the figures `fig_*.png`.
