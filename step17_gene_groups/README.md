# Step 17. Who falls more than expected and who holds: gene groups and their functions

Done on 5 December 2026.

## Question

The penalty for the size of distal input is an average effect, about 5 % of the response variance. Which functional
programs of the cell fall **more** than the model predicts, and which genes **escape** with the same number of
enhancers?

It was computed on the cluster in the `hcmv` environment from `environment.yml`, Python 3.12, numpy 2.5.5, pandas 3.1.2,
statsmodels 0.15.0 and gseapy 1.3.2. Scripts are `scripts/70_groups.py`, `71_enrich.py` and `72_matched.py`, and the input
is `step13_flexible_models/inputs/genes.tsv.gz` with 6 426 genes that have at least one distal element.

## Setup

We fit model 2 of step 7 with OLS and HC3, `response ~ ln(1+n) + ΔTEAD1_dist + ΔTEAD1_prom + log2TPM_UI + promoter CpG o/e +
log length + ATAC_prom + H3K27ac_prom + gene class`, separately on 5 outcomes, HS68 `dRNA` and the unshrunk MLE LFC of NHDF
total and TT-seq at 72 and 96 h. The residual is observed minus predicted, the residuals of the five sets are z scored and
averaged into `res_consensus`, and the pairwise Spearman of residuals is 0.48 to 0.87.

Genes are split into quartiles of total distal contact `l_sum_cc`, Q1 a small input and Q4 a big one, and **inside each
quartile** the residual is split into terciles, `vulnerable` that falls more than expected, `as_expected` and `resistant`.
This way we compare genes with the same landscape size. Enrichment is done with Enrichr on GO BP 2023, Reactome 2022 and
Hallmark 2020, with the same 6 424 genes as background. As an expression control in `72_matched.py` the residual terciles
are built inside cells of input quartile times log2TPM decile, so `resistant` and `vulnerable` are matched on baseline
expression, medians 1.22 against 1.23 and 1.45 against 1.48 with p = 0.97 and 0.83.

The model on the server matched step 7 to the third digit, β ln(1+n) = **−0.225 [−0.268; −0.183]** in HS68, −0.198 in TT 72 h,
−0.165 in TT 96 h, −0.145 in total 72 h and −0.129 in total 96 h.

## Results

### Big landscape: the fibroblast program falls

`Q4_vulnerable`, a big input and a drop stronger than predicted, has **270 terms at FDR < 0.10**, and after expression
matching the list is the same.

| Term | FDR | OR |
|---|---|---|
| Hallmark UV Response Dn | 1.9·10⁻¹² | 6.1 |
| Hallmark Epithelial Mesenchymal Transition | 2.2·10⁻¹¹ | 4.4 |
| Negative Regulation Of Cell Differentiation | 1.3·10⁻⁶ | 5.3 |
| Regulation Of Endothelial Cell Proliferation | 2.0·10⁻⁶ | 10.6 |
| Regulation Of Cell Migration | 4.7·10⁻⁶ | 3.2 |
| Regulation Of Angiogenesis | 1.6·10⁻⁵ | 4.9 |
| Cellular Response To TGF-β Stimulus | 4.3·10⁻⁵ | 5.8 |
| Extracellular Matrix Organization, Reactome | 3.1·10⁻⁵ | 3.5 |

So the drop beyond expectation sits in the **identity program of the fibroblast**, ECM, migration, angiogenesis, response
to TGF-β and EMT. This adds to step 11. Belonging to a program does not explain the penalty itself, Hallmark sets as fixed
effects hardly change β, but the **residual** of the model is explained by the program, so the virus hits hardest those
big landscape genes that define the cell type.

### Who holds with a big landscape: genes with an inducible promoter

The only stable category of `Q4_resistant` is **TNF-α Signaling via NF-κB**, FDR 0.0013 and OR 3.0, also 0.0013 after
expression matching, with GPCR and NTRK signalling at the border. Such genes are switched on by factors that sit on the
promoter like NF-κB, and not by a set of distal enhancers. This is the first direct hint of a way to escape, do not depend on
the distal input even if it is big.

### Small landscape: translation and mitochondrial genes hold

`Q1_resistant` has translation, rRNA processing, ribosome biogenesis and mitochondrial translation at FDR 0.001 to 0.05.
After expression matching what stays is mitochondrial gene expression, OxPhos and mitochondrial translation at FDR 0.0012 to
0.065, while cytoplasmic translation terms go away, part of their enrichment was just high expression. These are
housekeeping genes with CpG promoters and one or two enhancers.

### Small landscape: interferon dependent genes fall

`Q1_vulnerable` has **Interferon Alpha Response**, FDR 0.0038 and OR 4.0, the same after matching, and regulation of cell
death. These genes fall more than the model predicts **without having a big distal input**. A plausible reason is that HCMV
directly blocks interferon signalling, IE1 and pp65 block STAT and IRF3, so this drop goes **not through enhancers** but
through signal transduction. For us it is a useful control case, the model residual catches mechanisms that have nothing to
do with the landscape.

### What else differs between groups

From `results/group_features.tsv`. In Q4 `vulnerable` genes have **more** total contact, 5.87 against 6.15 in log with
p = 1.3·10⁻¹², and more elements in the window, 6 against 8 with p = 4·10⁻⁷, although the number of linked elements is in
the model. So inside a quartile input size keeps separating the outcome, in line with the main conclusion. `vulnerable`
genes in Q4 also have more GC rich promoters, 0.561 against 0.582 with p = 9·10⁻⁴, and a slightly higher TEAD1 share of
input. TEAD1 loss differs only weakly between groups, −1.62 against −1.71 with p = 0.002 in Q4 and −1.25 against −1.07 in Q1.

## Two axes on the genes of the paper itself

Script `scripts/73_two_axes.py` splits the fit of model 2 into contributions centred on an average gene, `c_TEAD` for TEAD1
loss distal and on the promoter, `c_size` for input size ln(1+n), `c_other` for the other covariates, and the residual.

Why does the paper's mechanism hardly separate genes? TEAD1 loss in HS68 is practically universal, 75 % of genes have
ΔTEAD1_dist < −1 log2 with IQR from −1.87 to −1.01. So in a between gene model it explains the general shift down but
almost none of the **differences** between genes, the SD of `c_TEAD` is 0.052 log2 against 0.150 for `c_size`. This is not a
contradiction with the paper but a split of roles, TEAD1 sets the general response and input size decides who suffers more.

| Gene | ΔRNA | elements | c_TEAD | c_size | c_other | residual |
|---|---|---|---|---|---|---|
| THBS1 | −5.81 | 29 | −0.07 | −0.41 | −0.45 | −3.81 |
| WNT5A | −3.98 | 30 | −0.04 | −0.41 | −0.98 | −1.47 |
| TEAD1 | −1.86 | 19 | +0.03 | −0.32 | +0.01 | −1.33 |
| WWTR1, TAZ | −1.19 | 19 | −0.05 | −0.32 | −0.88 | +0.31 |
| YAP1 | −0.75 | 7 | −0.06 | −0.11 | +0.02 | −0.35 |
| LATS1 | −0.24 | 3 | 0.00 | +0.05 | +0.26 | −0.29 |

The key genes of the paper have big residuals, a between gene model with R² ≈ 0.18 does not explain their drop fully, and
this has to be said directly. What is seen reliably is that all of them are big landscape genes, median 14 elements against
4 in the whole sample.

## How our result fits together with the paper

**Inside the Hippo set of the paper, supp13, it is landscape size that predicts which gene responded.**

| supp13 subgroup | n | median elements | median contact | share in Q4 | mean ΔRNA |
|---|---|---|---|---|---|
| classified as DEG | 21 | 8 | 6.16 | 62 % | −2.15 |
| Insignificant | 51 | 5 | 5.09 | 35 % | −0.22 |
| all genes of the sample | 6 426 | 4 | | 25 % | −0.29 |

In a logistic regression of DEG against Insignificant inside the Hippo set the β of total contact is **+0.74 [+0.23; +1.25]**
with p = 0.004, with adjustment for expression and log baseMean, that is for statistical power, **+0.66 [+0.15; +1.17]** with
p = 0.012, and with ΔTEAD1_dist added +0.67 with p = 0.015. The set is small, n = 72, but sign and size are stable. Over the
whole transcriptome it is the same, the chance to be strongly down with ΔRNA < −1 grows with input size, β = **+0.509 [+0.451;
+0.567]** per unit of log contact with p = 2·10⁻⁶⁶ after adjusting for expression, baseMean and TEAD1 loss. Among strongly
down genes 43 % are from the top input quartile, and among strongly up genes 11 %.

For the report we would put it like this. The paper showed which factor is switched off, TEAD1, and which pathway is hit,
Hippo and YAP. We show **who exactly inside this pathway falls**, the genes with many distal enhancers. TEAD1 loss is almost
the same for all genes and so it does not explain the spread of the response, the size of distal input does.

## Conclusion

The average penalty per enhancer splits into meaningful biological parts. Big landscape genes that define fibroblast
identity, ECM, migration, angiogenesis and TGF-β with EMT, fall the most, because they are the ones that hang on many
enhancers and pay for it. Among big landscape genes the ones whose promoter is switched on by a signalling pathway like
NF-κB escape. Translation and mitochondrial genes with a small input are stable. Interferon dependent genes fall for another
reason not tied to the landscape. And inside the Hippo set of the paper the genes that responded are exactly the big
landscape ones, so our result does not compete with the paper but explains the spread inside it.

## Limitations

`resistant` and `vulnerable` are model residuals, so this is relative and not absolute resistance. The tercile cuts are
arbitrary and the result was checked only by expression matching. Enrichr enrichment depends on the library versions, GO BP
2023, Reactome 2022 and Hallmark 2020. Hallmark terms overlap each other, so 270 significant terms are not 270 independent
findings. Causality is not shown, this is a description of which programs go together with the extra drop.

## Files in `results/`

| File | What |
|---|---|
| `groups.tsv.gz`, `groups_matched.tsv.gz` | genes with residuals, input quartiles and groups |
| `group_features.tsv` | features of `resistant` against `vulnerable` in Q1 and Q4 |
| `enrich_<Q>_<group>.tsv` | full enrichment on GO BP, Reactome and Hallmark |
| `enrich_m_<Q>_<group>.tsv` | the same after expression matching |
| `two_axes_genes.tsv`, `two_axes_sets.tsv` | split into contributions per gene and per set |
| `report_groups.txt`, `report_enrich.txt`, `report_matched.txt`, `report_two_axes.txt` | logs |

## How to run

From the repository root in the `hcmv` environment. Script 71 needs internet because it calls Enrichr.

```bash
python step17_gene_groups/scripts/70_groups.py
python step17_gene_groups/scripts/71_enrich.py
python step17_gene_groups/scripts/72_matched.py
python step17_gene_groups/scripts/73_two_axes.py
```
