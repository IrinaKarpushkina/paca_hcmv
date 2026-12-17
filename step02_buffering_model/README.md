# Step 2. Do elements without TEAD1 buffer the TEAD1 loss

Done on 27 September 2026. Scripts are `scripts/15_buffering_model.py`, `scripts/16_model_figures.py` and the Slurm
job `scripts/15_model.sbatch`. Inputs are the tables of step 1 and the differential tables from the paper.

## Data and variables

| Variable | How it is computed | Source |
|---|---|---|
| ΔRNA | log2FC HCMV vs UI from DESeq2 with `betaPrior=TRUE`, so already shrunken, for all genes with an LFC and not only DEGs | `supp11`, sheets DEG, Insignificant and Low Count, 26 161 genes |
| ΔTEAD1_dist | mean TEAD1 LFC over linked active distal elements with a UI TEAD1 peak, weighted by the ABC weight of the link | DiffBind TEAD1 in `supp8`, 79 275 peaks; 25 349 of 25 350 TEAD1 elements have an LFC |
| A_TEAD1, A_nonTEAD1 | sum of ABC weights, activity times loop strength, of linked elements with and without TEAD1; the model uses log(1 + A) | step 1 |
| I(has element without TEAD1) | 1 if A_nonTEAD1 > 0 | step 1 |
| ΔA_nonTEAD1 | weighted mean activity change of elements without TEAD1, ½(ΔATAC + ΔH3K27ac) | DiffBind ATAC in `supp2` where the HFF sheet is HS68, DiffBind H3K27ac in `supp8`; no overlap gives 0, this is 0.1 % of elements |
| ΔTEAD1_prom, TEAD1 on promoter | Ira's definition, gene TSS ± 1 kb ∩ TEAD1 peaks of `supp8`, mean LFC; no peak gives 0 and indicator 0 | recomputed for all genes |
| UI promoter ATAC and H3K27ac | log(1 + mean bigWig signal) at TSS ± 1 kb | GEO |
| log2 TPM UI | baseline expression | step 1 |

The model is OLS with HC3 errors and centred continuous predictors:

ΔRNA ~ ΔTEAD1_prom + TEAD1_prom + ΔTEAD1_dist + log(1+A_TEAD1) + log(1+A_nonTEAD1) + I(A_nonTEAD1>0) + **ΔTEAD1_dist × log(1+A_nonTEAD1)** + ΔA_nonTEAD1 + log2 TPM_UI + ATAC_prom + H3K27ac_prom

The main model uses all expressed genes with at least one TEAD1 element linked by HiChIP, this is 6 264 genes and
1 665 of them have only TEAD1 elements. Genes without links are not in the model. As robustness checks we ran the
same model on genes with a mixed landscape, 4 599 genes where the indicator is constant and dropped, and with
links from a ±100 kb window instead of HiChIP, 6 851 genes. As a control we described ΔRNA of 731 genes that have
only distal elements without TEAD1. Our promoter recomputation agrees with Ira's table completely on the 494
shared genes, r = 1.00, and the other 186 of her 680 genes are not in the model because TPM UI < 0.5 or they have
no HiChIP links.

## Results

| Term | β with HC3 | p | Meaning |
|---|---|---|---|
| ΔTEAD1_prom | +0.20 | 1 × 10⁻⁷ | TEAD1 loss on the promoter goes with RNA drop |
| ΔTEAD1_dist | +0.14 | 6 × 10⁻⁹ | TEAD1 loss on distal elements goes with RNA drop, independent of the promoter |
| log(1+A_TEAD1) | −0.14 | 1 × 10⁻²⁶ | the bigger the TEAD1 input, the stronger the drop |
| log(1+A_nonTEAD1) | −0.05 | 0.001 | the bigger the input without TEAD1, the stronger the drop |
| I(has element without TEAD1) | +0.11 | 0.03 | just having an alternative gives a slightly smaller drop |
| **ΔTEAD1_dist × log(1+A_nonTEAD1)** | **+0.043** | **0.004** | **dependence on TEAD1 loss is stronger with more input without TEAD1** |
| ΔA_nonTEAD1 | +0.13 | 2 × 10⁻⁸ | elements without TEAD1 lose activity together with the RNA drop |
| log2 TPM UI | −0.16 | 2 × 10⁻⁵⁹ | highly expressed genes fall more |
| promoter ATAC | +0.58 | 3 × 10⁻²¹ | an open promoter means a smaller drop |

R² = 0.15 and the max VIF is 3.6. TEAD1 loss is almost everywhere, median ΔTEAD1_dist is −1.57 and 95 % of genes
are below −0.59.

| Model | N | Interaction β | p |
|---|---|---|---|
| main, HiChIP | 6 264 | +0.043 | 0.004 |
| mixed only, HiChIP | 4 599 | +0.065 | 0.012 |
| ±100 kb window | 6 851 | +0.10 | 0.60 |

In the control group genes without distal TEAD1 have median ΔRNA +0.03, and genes with TEAD1 elements −0.14,
Mann–Whitney p = 5 × 10⁻⁷.

![Step 2 model](results/step2_buffering_model.jpg)

## What it means

Buffering in the form we can test does not hold, the sign is opposite. Buffering would mean a negative interaction,
so that with more input without TEAD1 the RNA would depend less on TEAD1 loss. We got a positive one, +0.043 with
p = 0.004. The slope of ΔRNA on ΔTEAD1_dist grows from 0.05 for genes without alternatives to 0.25 for genes with a
big input without TEAD1 at the 90th percentile. Genes that sit in a big active landscape are **more** sensitive to
distal TEAD1 loss, panel B. The mixed subset gives the same, +0.065 with p = 0.012.

Elements without TEAD1 are not stable, they go down together with the gene. ΔA_nonTEAD1 is significant, +0.13,
so where these elements lose openness and acetylation the RNA falls more. The interaction stays when this term is
in the model, but the picture fits better with one big regulatory hub that degrades as a whole during infection
than with independent alternative enhancers. A weak trace of protection is only in the fact of having an
alternative at all, the indicator is +0.11 with p = 0.03 at average loss, while the amount of input without TEAD1
does not protect, β = −0.05.

Distal TEAD1 loss contributes independently from the promoter, both terms are significant and the VIFs are low.
The control group without distal TEAD1 on average does not change, while genes with TEAD1 elements go down.

The interaction result depends on how elements are linked to genes. With the ±100 kb window it is not significant,
p = 0.60 with a wide interval. The conclusion relies on HiChIP links, and a window that misses about 73 % of links
longer than 100 kb does not reproduce it.

## Limitations

The data is observational, so we talk about associations and not causality. R² = 0.15 means most of the expression
change is explained by other things like direct viral action, promoter mechanisms or the interferon response.
Effects are moderate, the difference of slopes between the extreme groups is about 0.2 log2FC per unit of TEAD1
LFC. LFCs for TEAD1, ATAC and H3K27ac come from the authors DiffBind, there are no ChIP replicates in GEO so we
can not recompute them. HiChIP resolution and its bias to acetylated regions are the same as in step 1.

## Files

| File | Content |
|---|---|
| `model_genes_HiChIP.tsv.gz` | all model variables per gene with key `gene_id`, promoter ones included |
| `element_changes.tsv.gz` | LFC of TEAD1, ATAC, H3K27ac and activity change for active distal elements |
| `model_main_HiChIP.tsv`, `model_mixed_only_HiChIP.tsv`, `model_window100kb.tsv` | coefficients, HC3 errors, p and 95 % CI |
| `step2_stats.json` | N, R², VIF, key coefficients and the control |
| `step2_buffering_model.jpg` | A is the coefficients of the main model; B is ΔRNA by TEAD1 loss in groups by input without TEAD1, none, lower or upper third, bin means with 95 % CI and a linear fit; C is the interaction in three models; D is the control group |

## Addition: stratified comparison and standard interaction plots

Script `scripts/17_stratified_and_effects.py`, figures `step2b_stratified.jpg` and
`step2b_interaction_standard.jpg`, cell table `stratified_cells.tsv` and numbers in `step2b_stats.json`.

The stratification does not depend on the model form. Genes are split into quartiles of distal TEAD1 loss times
terciles of TEAD1 input, 12 cells, and inside each cell we compare genes with only TEAD1 elements, with small and
with big input without TEAD1, where the threshold is the median of nonzero input. The pooled inverse variance
difference many alternatives minus TEAD1 only is **−0.14 log2FC [−0.21; −0.06]**, and few minus TEAD1 only is −0.05
[−0.11; +0.02]. The gap is there in the small and large terciles of TEAD1 input but not in the medium one, and we
dont see the gap growing with the strength of loss inside strata, so in strata it is more a shift of level than a
different slope.

The simple slopes from the main model with other factors at their mean say that at strong TEAD1 loss of −2.5 genes
with a big alternative input fall to −0.57 against −0.35 for TEAD1 only genes, and at weak loss the lines meet. By
Johnson–Neyman the slope of ΔRNA on TEAD1 loss is significantly above zero for log(1 + A_nonTEAD1) ≥ 0.17, that is
practically at any nonzero input without TEAD1. For genes with only TEAD1 elements the slope is 0.05 and its interval
includes zero, so the size of distal TEAD1 loss does not predict their expression change. The slope is 0.14 at the
median of few and 0.21 at the median of many. In the half of genes with the strongest TEAD1 loss the ECDF of ΔRNA
for genes with big input without TEAD1 is shifted left compared to TEAD1 only genes, KS p = 1 × 10⁻¹⁷, while genes
with small input are almost the same as TEAD1 only.

So the conclusion does not change. At the same TEAD1 loss and the same TEAD1 part, genes with a big landscape
without TEAD1 lose more expression, not less. The stratified check confirms the level shift independent of the
model, the steeper slope is seen in the model plots but is weak inside strata.

### Heterogeneity across terciles of TEAD1 input

Script `scripts/18_tercile_heterogeneity.py`. The difference many alternatives minus TEAD1 only is not homogeneous
over the 12 cells, Cochran Q = 27.1 with df = 11 where the 5 % threshold is 19.7, and between terciles Q = 18.9 with
df = 2. So the picture in the medium tercile is not noise, the effect really differs by tercile.

| Tercile of TEAD1 input | Raw difference, 95 % CI | Adjusted* | Adjusted + ΔA_nonTEAD1 |
|---|---|---|---|
| small | −0.29 ± 0.14 | −0.29 ± 0.13 | −0.26 ± 0.13 |
| medium | +0.04 ± 0.11 | +0.02 ± 0.11 | +0.07 ± 0.12 |
| large | −0.31 ± 0.15 | −0.10 ± 0.16 | +0.02 ± 0.17 |

\* OLS inside the tercile with the alternatives group, ΔTEAD1_dist, log(1+A_TEAD1), log2 TPM, ΔTEAD1_prom, TEAD1 on
promoter and promoter ATAC.

In the small tercile the effect survives the adjustments and also the activity drop of alternative elements, so
for genes with a small TEAD1 input a big landscape without TEAD1 by itself goes with a stronger expression drop. In
the large tercile the raw effect is explained by composition, the many group has more TEAD1 input inside the
tercile and higher expression, and by the joint drop of alternative elements, after adjustment it is not
significant. In the medium tercile there is no effect raw or adjusted, the covariate medians are almost the same
between groups, and we can not explain the absence with the variables we have. The tercile analysis was done post
hoc, so it describes heterogeneity and is not a separate result.

### Is it just a class of genes

Script `scripts/19_gene_class.py`, with `step2d_stats.json` and `step2d_gene_class.jpg`. We checked if a big
landscape without TEAD1 is simply a marker of some class of genes, with Fisher tests on GO BP 2023, KEGG 2021 and
MSigDB Hallmark from Enrichr, comparing many alternatives against TEAD1 only.

In the small tercile of TEAD1 input, where the effect is robust, 259 vs 872 genes, there is not a single term with
FDR < 0.05, so here the effect is not tied to any visible functional class. Over all genes, 2 299 vs 1 665, genes
with a big alternative landscape are enriched in fibroblast identity and inflammation programs like EMT with OR
3.9, TNFα/NF-κB, hypoxia, focal adhesion and actin organisation. Genes of the top five terms, 298 in the model, fall
very strongly during infection, median ΔRNA −1.16 against −0.11.

When we add a class indicator for genes of the top five terms, in the small tercile the difference many minus TEAD1
only goes from −0.29 to −0.26 with class and to −0.23 with class and ΔA_nonTEAD1, p = 0.001, so it stays. In the main
model the class term is strong, β = −0.77 with p = 1 × 10⁻¹⁸ and R² going from 0.15 to 0.17, but the interaction
ΔTEAD1_dist × log(1+A_nonTEAD1) stays at +0.039 with p = 0.008, and only the indicator of having alternatives loses
significance, p = 0.08.

So the gene class of EMT, adhesion and inflammation is a strong separate factor of expression drop and partly
overlaps with a big landscape, but it does not explain the effect of the landscape without TEAD1.

For the check on independent data we saved `gene_groups_for_H2.tsv.gz` with key `gene_id` and column `group_H2`. The
group `smallTEAD1_manyAlt`, 259 genes, against `TEAD1_only`, 1 665 genes, falls in HS68 by about 0.26 to 0.29 log2FC
more at equal TEAD1 loss, independent of functional class. The column `cls` marks genes of EMT, adhesion and
inflammation programs with a big landscape where we expect a strong drop. For each gene we also kept ΔTEAD1_dist,
A_TEAD1 and A_nonTEAD1 from HS68 so the interaction can be tested on expression data.
