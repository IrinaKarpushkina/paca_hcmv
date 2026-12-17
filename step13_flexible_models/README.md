# Step 13. Is it an artefact of linearity? Flexible models against the linear one

Done on 24 and 25 November 2026.

## Question

Model 2 found the penalty for the size of the distal landscape, β = −0.225 for log(1+n), but it explains little, R² is
about 0.19. Do models that are not forced into a linear form find the same effect? We tried gradient boosting with
LightGBM and a neural network on the set of elements, which is never given a ready feature like number of elements.

Scripts are `scripts/40_build_inputs.py` that builds the tables in `inputs/`, `41_gbm.py` and `42_set_model.py` that ran
on the cluster with 8 CPU, and `43_figures.py`. Shared functions are in `scripts/common.py`. The ML environment had
Python 3.12, LightGBM 4.7.0, scikit-learn 1.9.1, SHAP 0.54.1 and torch 2.15.0 on CPU.

## Setup

We use 6 995 genes with at least one distal element linked by a HiChIP loop. The outcomes are HS68 `dRNA`, which are
the shrunken LFC of supp11, and the **unshrunk** MLE LFC of NHDF total and TT-seq at 72 and 96 h, with features from
HS68. Validation is on 5 blocks made of **whole chromosomes** so nothing leaks through shared enhancers or
neighbourhood, R² is out of sample, and differences ΔR² come with a paired bootstrap over genes, 500 times. Element
features know the strand, so the offset from the TSS is upstream or downstream along transcription.

The feature sets are the same for OLS and GBM.

| Set | What is inside |
|---|---|
| S0 | gene and promoter, so expression, CpG, length, promoter ATAC, H3K27ac and TEAD1, class, TEAD1 loss and promoter changes |
| size-free | S0 plus a description of the landscape without its size, means and shares of activity, distance, TEAD1 share, motifs, GC, shared elements, and mean element changes |
| size | S0 plus size, number of elements and contact in distance bins of 0–10, 10–50, 50–200, 200–1000 and over 1000 kb times upstream and downstream |
| full | everything together plus total activity and number of TEAD1 elements per bin |
| full without side | full with upstream and downstream added together |
| full without TEAD1 | full without TEAD1 loss, TEAD1 counts and TEAD1 shares, the promoter TEAD1 inside promoter changes stays |

The neural network is a deep sets model with attention. Each gene is the set of its elements with 19 features per
element plus a gene vector of 16. We tried pooling by `mean`, an attention weighted mean that sees **which** inputs
there are but **not how many**, by `sum` that sees how many too, by `mean+sum`, and `sum_noTEAD1` without any TEAD1
information. Three seeds per block with early stopping.

## Results

### Flexible models predict better, and the gain from landscape size stays

Out of sample R² in HS68 goes from 0.251 to 0.299 for OLS from S0 to full, from 0.314 to 0.362 for GBM, and the
network gives 0.322 with the gene alone and 0.363 to 0.378 with elements. These R² are higher than in step 11 because
S0 has the promoter changes during infection in it.

The unique contribution of size on top of the size-free description, full minus size-free, ΔR² with 95 % CI:

| Outcome | OLS | GBM |
|---|---|---|
| HS68 48 h | +0.021 [+0.013; +0.031] | +0.012 [+0.004; +0.019] |
| NHDF total 72 h | +0.013 [+0.006; +0.021] | +0.007 [0.000; +0.014] |
| NHDF total 96 h | +0.012 [+0.005; +0.019] | +0.005 [−0.002; +0.012] |
| NHDF TT-seq 72 h | +0.021 [+0.013; +0.030] | +0.016 [+0.008; +0.023] |
| NHDF TT-seq 96 h | +0.017 [+0.009; +0.025] | +0.010 [+0.003; +0.017] |

For the network, access to the number of inputs, `sum` against `mean`, gives +0.0105 [+0.002; +0.019] in HS68 and
`mean+sum` against `mean` +0.008 [+0.003; +0.014]. In TT-seq 72 h it is +0.005 [0.000; +0.010], and `sum` against `mean`
there is −0.003, not significant.

### Boosting learns the same convex shape of the penalty by itself

In SHAP of the GBM on HS68 the size features are the second most important group after the gene features, mean |SHAP|
0.176, against 0.116 for the size-free description, 0.100 for element changes, 0.026 for TEAD1 loss and 0.006 for the
number of TEAD1 elements. The median SHAP of size by number of elements is +0.18 for 1 element, +0.08 for 4–5, −0.01
for 6–8, −0.19 for 9–12, −0.42 for 13–20 and −0.76 for 21 and more. It is monotonic and convex like the observed ΔRNA
and the GAM of step 11, and nobody forced a linear form on it. At the same size the total activity of the landscape
protects, the SHAP of activity grows with element number to +0.10 at 21 and more.

### The network says more of its own inputs means a lower prediction

We did a counterfactual test on held out genes with at least 8 elements, n = 1 481. We keep k random **own** elements of
the gene, so the composition is the same and only the number changes. Relative to k = 1 the prediction is −0.037 at
k = 2, −0.081 at k = 4 and −0.147 at k = 8, with medians −0.02, −0.05 and −0.11, and it is below k = 1 for 62, 76 and
83 % of genes. Removing **one** element raises the prediction, so an element is a liability and not a reserve. For a
TEAD1 element it is +0.013 and for a non TEAD1 one +0.004, the difference +0.009 [+0.006; +0.013] means TEAD1 elements
weigh a bit more but the effect is small.

### What carries no information

The side of the element relative to the gene gives ΔR² from −0.004 to +0.001 for all outcomes and models. All TEAD1
information beyond promoter changes can be removed without loss, GBM changes by −0.004 to −0.001 and the network
without TEAD1 is even slightly better, −0.0075 [−0.015; 0.000].

### The H1 contrast on model predictions

The observed difference manyAlt minus TEAD1-only is −0.246 [−0.387; −0.105].

| Model and features | manyAlt minus TEAD1-only in predictions |
|---|---|
| no landscape, OLS and GBM | −0.10 and −0.10 |
| landscape without size, OLS and GBM | −0.07 and −0.07 |
| **only size**, OLS and GBM | **−0.20 and −0.16** |
| full, OLS and GBM | −0.17 and −0.10 |
| network, all variants | −0.04 to −0.10 |

About −0.10 of the gap can be predicted already from gene and promoter features. The extra part is reproduced by
models with size features and not by the size-free description. The network does not reproduce the H1 gap, because
the H1 groups differ in the range of 1 to 5 elements where the penalty is almost flat, and the network signal is mostly
in the tail.

### Transfer from HS68 to NHDF

Predictions trained on HS68 on other chromosomes correlate with NHDF, and the landscape makes the transfer better. For
GBM the Spearman goes from 0.341 to 0.385 for TT 72 h, 0.308 to 0.348 for TT 96 h, 0.404 to 0.430 for total 72 h and
0.385 to 0.407 for total 96 h.

## Conclusion

The landscape size effect is not an artefact of the linear form. Boosting and the network, which have no form given,
both get a stable unique out of sample gain from size in HS68 and in the unshrunk NHDF LFC, both recover the same
convex dependence, and the network lowers its prediction when own inputs of a gene are added. The enhancer side and
TEAD1 information beyond the promoter are not needed by any model. The weakest part is the H1 group contrast, its extra
part comes back only in models with explicit size features and not in the network, which fits with the penalty being
concentrated in genes with many inputs.

## Limitations

There was one hyperparameter setting per model without tuning and an ensemble of 3 seeds. HS68 `dRNA` are shrunken LFC
and unshrunk MLE exist only for NHDF, where features are from HS68 and not measured in NHDF. The size-free set
indirectly knows about small n, because shares are 0 or 1 for genes with one element, so the size contribution is
estimated conservatively. The data is observational, so models show that the association is robust but not that it is
causal.

## Files in `results/`

| File | Content |
|---|---|
| `report_gbm.txt`, `report_set_model.txt` | full logs |
| `r2_oof.tsv`, `delta_r2.tsv` | out of sample R² and ΔR² with CI |
| `h1_contrast_on_predictions.tsv`, `set_model_h1.tsv` | H1 contrast on predictions |
| `shap_group_sums_per_gene.tsv.gz`, `shap_by_n_elements.tsv` | SHAP by feature group |
| `transfer_hs68_to_nhdf.tsv` | transfer |
| `set_model_r2.tsv`, `set_model_oof_predictions.tsv.gz` | network |
| `counterfactual_dose_within_gene.tsv.gz`, `counterfactual_identity.tsv.gz` | counterfactual tests |
| `fig_step13_flexible_models.png` | figure |

## Version 2, the comparison with step 11

Scripts `scripts/41b_gbm_v2.py` and `scripts/42b_set_model_v2.py`, files `results/*_v2*`. We changed a few things so the
setup matches Ira's step 11. There is no `lbm`, the log baseMean of DESeq2. In the first version it gave about +0.07 R²,
OLS full went from 0.299 to 0.228 without it, because HS68 ΔRNA are shrunken LFC and the amount of shrinkage depends on
read count, so the model partly predicted shrinkage and not biology. We used 6 chromosome blocks with `GroupKFold(6)` by
chromosome like `step11_nonlinear/scripts/c_models.py`, bootstrap over chromosomes instead of genes because genes on one
chromosome are not independent, and added the step 11 test that drops only counts and contact,
`S_full_minus_counts`, next to the test that drops everything that depends on size. The header of point 1 in
`report_gbm_v2.txt` still says 5 folds, in fact there were 6.

| | step 11, Ira | step 13 v2 |
|---|---|---|
| R² HS68, OLS and GBM | 0.241 and 0.276 with HistGB, 0.293 with LightGBM | 0.227 and 0.283 |
| whole distal landscape, GBM ΔR² | +0.04 to +0.065 | +0.054 |
| only counts and contact, HS68, OLS and GBM | +0.012 and +0.001, n.s. | +0.006 [0.000; +0.012] and +0.003 [−0.003; +0.009], n.s. |
| only counts and contact, NHDF TT-seq 72 h, OLS and GBM | | +0.013 [+0.008; +0.019] and **+0.011 [+0.007; +0.015]** |
| everything that depends on size, HS68, OLS and GBM | | +0.020 [+0.011; +0.028] and +0.007 [−0.001; +0.016], n.s. |
| everything that depends on size, NHDF TT-seq 72 h, GBM | | +0.010 [+0.005; +0.016] |
| TEAD1 information | about 0 | about 0, −0.002 to −0.001 |
| transfer to NHDF TT-seq 72 h, Spearman, GBM | 0.41 | 0.405 |

The v2 network gets R² 0.239 in HS68 with the gene alone and 0.282 to 0.286 with elements, +0.041 to +0.043. Access to
the number of inputs adds nothing in HS68, `mean+sum` minus `mean` is +0.004 [−0.002; +0.009], but adds +0.007 [+0.003;
+0.009] in NHDF TT-seq 72 h. TEAD1 is not needed, ±0.001. The counterfactual dose inside a gene did not change, k = 8 own
elements against k = 1 gives −0.147 with median −0.116 and 84 % of genes lower. Removing one element raises the
prediction, TEAD1 +0.014 and non TEAD1 +0.005, and the H1 contrast on predictions is −0.04 to −0.09 as before. In GBM v2
SHAP size is again the second group, 0.172 after gene features with 0.297, and the median size SHAP goes from +0.18 at
1 element to −0.79 at 21 and more, the same shape.

So in the step 11 setup our results agree with Ira's. The whole landscape carries about 0.05 R² in any model,
composition and TEAD1 are not needed, and the unique contribution of just counts and contact in HS68 is not significant
for flexible models, because they rebuild size from similar features. What is new is that on the unshrunk NHDF TT-seq
72 h LFC the unique size contribution is significant both for boosting, +0.010 to +0.011, and for the network, +0.007.
And the network, without a ready size feature, learns the counterfactual dose where more own inputs means a lower
prediction.

## 13c and 13d. Interactions in SHAP, PCA of features and a consensus response over 5 sets

Scripts `scripts/44_interactions.py` and `scripts/45_pca_consensus.py`. Files are `results/report_interactions.txt`,
`shap_interaction_pairs.tsv`, `report_pca_consensus.txt`, `pca_landscape_loadings.tsv`, `model2_on_consensus.tsv` and
`consensus_response_pc1.tsv.gz`.

### 13c. Splitting boosting into main effects and interactions

This is like a functional ANOVA. A compact LightGBM with 25 interpretable features and no baseMean has out of sample R²
0.282 over 6 chromosome blocks, the same as the full set, and we computed SHAP interaction values on all 6 995 genes.

Total contact with distal elements `l_cc_tot`, that is the input size, is the second strongest feature with mean |SHAP|
0.167, almost equal to baseline expression with 0.170. TEAD1 features are the weakest, distal TEAD1 loss 0.018, number
of non TEAD1 elements 0.009 and TEAD1 share of input 0.005. Interactions make about half of the total |SHAP|, 51 %, but
they are spread over 300 pairs and none is strong. The strongest are size times element activity change, 0.030 and
number 1 of 300, and size times element GC, 0.022, the same as in step 7 where the per element penalty is bigger when
elements lose more activity and are more AT rich. For size times landscape strength, at weak mean element activity size
penalises more with slope −0.012, and at strong activity the penalty softens, +0.007. This matches step 11, the number of
inputs hurts and their strength helps.

The H1 interaction, TEAD1 loss times input without TEAD1 which is β₇ of model 1, is practically absent in boosting, 0.001
and number 267 of 300. The slope on TEAD1 loss by terciles of input without TEAD1 is +0.017, +0.013 and +0.025, while in
model 1 it went from 0.145 to 0.28. Like the GAM of step 11 with ΔAIC −15 and pseudo R² +0.003, the flexible model does
not confirm β₇ as a visible effect. What is robust is the main effect of size and not the interaction with TEAD1.

### 13d. PCA

Over 20 landscape descriptors, the number of elements, total contact and total activity form one block, Spearman 0.85 to
0.90, and load together on PC1 to PC3, which is why flexible models can swap one for another. No component dominates,
PC1 has 25 % and PC2 19 %, and the correlation of components with ΔRNA is moderate, −0.19 for PC1.

For the consensus response of a gene over 5 sets, HS68 48 h and NHDF total and TT-seq at 72 and 96 h with unshrunk LFC
on 6 603 genes, PC1 explains **83 %** of the response variance and all sets load almost equally, 0.42 to 0.47. Model 2 on
PC1 in SD units gives:

| Outcome | log(1+n), SD with 95 % CI | TEAD1 share, SD |
|---|---|---|
| **consensus response, PC1** | **−0.169 [−0.208; −0.129]** | −0.007 [−0.083; +0.069] |
| HS68 48 h | −0.201 [−0.240; −0.161] | +0.032 |
| NHDF total 72 and 96 h | −0.134 and −0.114 | −0.021 and +0.021 |
| NHDF TT-seq 72 and 96 h | −0.180 and −0.146 | −0.024 and −0.038 |

The median of PC1 over deciles of total contact is +0.38, +0.28, +0.29, +0.27, +0.23, +0.22, +0.13, +0.02, −0.13 and
**−0.69** SD, the same threshold shape on the consensus of five sets.

### Conclusion of 13c and 13d

The penalty for the size of distal input is a main effect and not an interaction, and it holds on a response that is
shared between two cell lines, two time points and two RNA fractions. The interaction with TEAD1 loss, β₇ of the first
H1 formulation, is not confirmed as visible by the flexible models, so in the report it should be presented as a result
of the linear model and not as a robust effect.
