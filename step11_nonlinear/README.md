# Step 11: robustness checks and nonlinear models (4 Nov 2026)

Input: `step09_contact_vs_mark/results/genes_contact.tsv.gz` (6,995 genes with ≥1 distal HiChIP link; it is the step-7
table plus contact change) and `step00_paper_reproduction/tables/gene_TPM_from_Salmon.tsv.gz`. Computed in the cloud container with Python 3,
statsmodels, scikit-learn 1.x, pygam. Scripts are in `scripts/` (`a_checks.py`, `c_models.py`, `d_extra.py`), run from the repo root.
Model 2 is reproduced exactly: `ln_all` −0.225 [−0.268; −0.183], n = 6,426, R² 0.181.
**Overlap with Vadim's step 10 (read after pulling):** step 10 already covers shrinkage (more thoroughly: baseMean quartiles, permutation null, NHDF MLE vs apeglm) and count vs contact (same conclusion). Step 10 also shows super-enhancer genes and genes with *shared* elements fall **less**, while the number of independent private inputs carries the penalty. The 'crowded hubs' wording below is corrected accordingly.

## A. Robustness

| Check | Result | Reading |
|---|---|---|
| Noise ceiling (Salmon TPM, replicate split-half) | r = 0.964, Spearman–Brown reliability 0.98 | R² 0.18 is **not** limited by replicate noise. About 80% of real, reproducible ΔRNA variance is unexplained by any chromatin feature we have. |
| How much does the landscape add to model 2? | covariates only 0.166 → with `ln_all` 0.181 (**+0.015**) | The headline penalty is real but explains ~1.5% of variance. |
| Expression filter (baseMean ≥ 50 / 200 / 1000) | −0.222 / −0.212 / −0.227 | Robust; not driven by low-count genes. |
| Unshrunk outcome (TPM log2FC mean of the 4 pairings) | −0.146 [−0.173; −0.118]; inverse-noise weighted −0.124 | Still clearly negative. The smaller number is partly a scale difference (pseudocount +1 compresses). Shrinkage did not create the effect. |
| Without baseline TPM (reviewer, Major 3) | −0.252 [−0.296; −0.209] | Answer for the reviewer. |

## B. Count vs contact (the issue flagged in the review)

| Model terms (+ model-2 covariates) | R² | coefficients |
|---|---|---|
| HiChIP count `ln_all` | 0.181 | −0.225 |
| contact sum `l_sum_cc` | 0.189 | −0.158 |
| both | 0.189 | `ln_all` **+0.008** (n.s.), `l_sum_cc` −0.162 |
| ±100 kb window count `ln_win` + contact | 0.193 | `ln_win` −0.118 [−0.159; −0.076], `l_sum_cc` −0.122 |
| all three | 0.193 | `ln_win` −0.119, `ln_all` −0.019 (n.s.), `l_sum_cc` −0.113 |

The same holds in NHDF (all 4 outcomes): `ln_all` is n.s. once contact is in, and `l_sum_cc` −0.09…−0.16 plus `ln_win` −0.04…−0.08 survive.
The slope of `l_sum_cc` is negative in every count quintile (−0.08…−0.38). The slope of `ln_all` within contact quintiles is n.s. except the top one.

**Reading:** the HiChIP element count is a proxy for **total baseline H3K27ac contact**. Two separable things remain: (1) how much
H3K27ac-HiChIP contact the promoter has, and (2) how many active elements lie nearby irrespective of loops. The claim "−0.035 per
element" should be rephrased as "the larger the distal input (total contact and number of nearby enhancers), the bigger the drop".
Caveat: H3K27ac HiChIP contact partly is acetylation, so (1) could also be read as "dependence on H3K27ac-rich hubs", which fits
the distal H3K27ac loss of step 8.

## C. Nonlinear models

Design: outcome HS68 ΔRNA (supp11). **Chromosome-blocked 6-fold CV**: whole chromosomes are held out, so genes sharing elements
cannot leak. Uncertainty comes from a chromosome bootstrap of out-of-fold predictions. Feature sets:
**A** baseline only (34 features: size, composition, shape, promoter, expression); **B** = A + HS68 infection changes (TEAD1 loss,
promoter ΔATAC/ΔH3K27ac, element dAct, contact change). Models: OLS (median impute + NA flags), gradient boosting
(sklearn HistGradientBoosting, depth 3, lr 0.04, early stopping; settings fixed in advance, not tuned on NHDF), and a GAM (pygam).

### C1. Predictive skill (out-of-fold)

| features | OLS R² | GBM R² |
|---|---|---|
| model-2 variables | 0.173 | 0.213 |
| promoter + expression only | 0.167 | 0.216 |
| promoter + its changes | 0.182 | 0.227 |
| A (baseline) | 0.218 | 0.256 |
| B (+ changes) | 0.241 | **0.276** |

* Nonlinearity helps: GBM − OLS on B = +0.035 [+0.025; +0.046]. Most of that gain is in the promoter/expression features.
* **The distal landscape as a whole adds ~0.05–0.06 R²** over promoter features in both model classes (0.182 → 0.241; 0.227 → 0.276),
  i.e. about 4× what `ln_all` alone adds in model 2.
* Even the best model reaches 0.28 against a reliability of 0.98, so the gene response is mostly driven by things outside these features.

### C2. Testing the hypotheses by dropping feature groups (set B; out-of-fold R² loss [chromosome-bootstrap 95% CI])

| dropped group | OLS | GBM |
|---|---|---|
| all size terms (HiChIP count, window count, contact sums) | **+0.012 [+0.006; +0.017]** | +0.001 [−0.005; +0.007] |
| contact sum only | **+0.007 [+0.004; +0.009]** | +0.000 |
| HiChIP count only | +0.001 (n.s.) | −0.001 |
| composition (TEAD1 share, motif shares, GC) | +0.002 (n.s.) | −0.000 |
| TEAD1 share terms | +0.000 | −0.000 |
| TEAD1 loss (distal, promoter, prom ΔTEAD1) | +0.001 (n.s.) | −0.002 |
| contact change | **+0.012 [+0.008; +0.017]** | +0.005 [−0.002; +0.011] |

**Reading:**
* **Composition never matters**, in either model: once size is known, TEAD1 share and motif make-up add nothing. This agrees with step 7
  ("size, not composition") and is now shown out of sample.
* **Size is necessary in the linear model but substitutable in the flexible one.** The GBM rebuilds it from correlated landscape features
  (max/mean activity, A_T, A_N, neighbourhood). The landscape signal is real (C1), but no single descriptor of it is uniquely needed. For
  the write-up: "landscape size" is the best *single linear summary*, not a uniquely identified mechanism.
* TEAD1 loss adds nothing out of sample beyond promoter ΔH3K27ac/ΔATAC, which already carry it.

### C3. Shapes (GAM, n = 6,426, pseudo-R² 0.234; partial effects centred at the median, q05 → q95)

| term | partial effect at q05, q25, q50, q75, q95 | p |
|---|---|---|
| contact sum `l_sum_cc` | +0.29, +0.15, 0, −0.25, **−0.87** | 4e-8 |
| window count `ln_win` | +0.03, +0.05, 0, −0.08, **−0.32** | 1e-9 |
| HiChIP count `ln_all` | flat (−0.06…0) | 0.18 |
| distal TEAD1 loss `dT_dist` | −0.21, −0.09, 0, +0.05, +0.01 | 3e-6 |
| non-TEAD1 activity `lA_N` | −0.06, −0.07, 0, +0.13, +0.31 | 1e-4 |

* **The penalty is convex: it is concentrated in the genes with the largest total distal input.** Contact and window count are almost flat up to the
  median and then fall steeply. Together with step 10 (super-enhancers and shared elements pay *less*; independent private inputs pay), this means that
  genes with many separate inputs pay increasingly more. It does **not** mean that crowded or shared hubs pay more. It also means losses accelerate rather than saturate, as step 7 said.
* At **fixed** contact and count, more *active* landscape (`lA_N`, and `lA_T` similarly) is protective. Quantity of inputs hurts, while their
  strength helps, which matches step 7 (a strong best element protects). Interpret with care because these terms are collinear.
* **H1 tested nonlinearly:** with a tensor term te(TEAD1 loss, non-TEAD1 landscape), the drop for the same TEAD1 loss
  (q75 → q25) is −0.07 at no alternative landscape, −0.14 at median and −0.18 at the 90th percentile. A large alternative landscape
  makes the gene **more**, not less, sensitive to TEAD1 loss. Buffering is again rejected with the same sign as β₇ (the interaction itself
  is small: ΔAIC −15, pseudo-R² +0.003). The GBM counterfactual (an extra −1 log2 TEAD1 loss on held-out genes) gives the same
  direction (ρ(effect, A_N) = −0.15).
* Count × contact: the window-count effect grows with contact (q25 → q90 of count: −0.18 / −0.23 / −0.27 at low/median/high contact).

### C4. Transfer to NHDF without leakage

Each NHDF gene is predicted by a model trained on HS68 **from other chromosomes only**. (A first version trained on all HS68 genes gave
optimistic numbers because the same genes are in both sets; it was discarded.) Spearman ρ (R² after linear calibration):

| NHDF outcome | model 2 (OLS) | B OLS | B GBM | NHDF self-CV GBM (ceiling for these features) | B GBM − model 2, ΔR² [95% CI] |
|---|---|---|---|---|---|
| total 72 h | 0.321 (0.143) | 0.375 (0.190) | 0.378 (0.219) | 0.404 (0.232) | [+0.064; +0.087] |
| total 96 h | 0.329 (0.163) | 0.375 (0.200) | 0.372 (0.217) | 0.389 (0.236) | [+0.040; +0.068] |
| TT 72 h | 0.335 (0.170) | 0.411 (0.237) | 0.407 (0.256) | 0.495 (0.302) | [+0.073; +0.096] |
| TT 96 h | 0.338 (0.165) | 0.386 (0.211) | 0.377 (0.226) | 0.500 (0.310) | [+0.045; +0.074] |

* The HS68-trained flexible model **beats model 2 in NHDF** (ΔR² +0.04…+0.10) and for total RNA gets almost as far as a model trained on
  NHDF itself. For TT-seq, NHDF-specific training does better (0.50 vs 0.41), so newly made RNA has structure the HS68 total-RNA model misses.
* For scale: HS68 ΔRNA itself predicts NHDF total 72 h with ρ = 0.79. The chromatin features capture only part of the shared response.

## D. What changes in the story

1. Robust: the landscape penalty survives the expression filter, unshrunk LFCs and removal of baseline TPM. The replicate noise ceiling is high, so the low R² is biology, not noise.
2. Rephrase "number of elements" as **size of distal input**: total H3K27ac contact plus number of nearby enhancers. The HiChIP count itself carries nothing extra.
3. New: the penalty is **convex**: genes with the largest total distal input pay disproportionately. Step 10 rules out super-enhancer collapse and competition for shared hubs, so the resource idea must be per input, not per hub. Prediction for scRNA: genes in the top quartile of distal input should fall first and furthest as infection progresses.
4. Composition (TEAD1 share, motifs) adds nothing out of sample, and buffering is rejected nonlinearly too.
5. The flexible model transfers to NHDF better than model 2, but the gain mostly comes from combining promoter and landscape features. It is not a single new mechanism.

## E. Limitations of this step

* The outcome for HS68 is still supp11 (shrunk). The unshrunk TPM check covers model 2 only, not the ML.
* GBM settings were fixed a priori, not nested-tuned; GAM smoothing was chosen by pygam's gridsearch on all HS68 (shapes are descriptive).
* Features computed on HS68 chromatin are applied to NHDF genes; this is association transfer, not a cell-type-independent prediction.
* All HiChIP features come from the pooled maps.

## F. Benchmark of other model classes (`scripts/e_bench.py`, `f_drop.py`, table `model_benchmark.tsv`)

Same 6 chromosome-blocked folds, same feature sets; NHDF columns use the held-out-chromosome predictions (leakage-free).
Hyperparameters were set once, a priori; none was tuned on held-out data or NHDF.

| model (set B) | HS68 R² | HS68 ρ | NHDF TT 72 h ρ | NHDF total 72 h ρ |
|---|---|---|---|---|
| OLS | 0.241 | 0.422 | 0.411 | 0.375 |
| kNN (k = 50) | 0.165 | 0.345 | 0.361 | 0.324 |
| SVR (RBF) | 0.243 | 0.418 | 0.392 | 0.362 |
| Extra trees | 0.246 | 0.424 | 0.401 | 0.371 |
| Random forest | 0.262 | 0.433 | 0.410 | 0.378 |
| Ridge on cubic splines (additive) | 0.265 | 0.436 | 0.419 | 0.386 |
| Elastic net, all pairwise interactions | 0.270 | 0.433 | 0.397 | 0.375 |
| MLP (64-32) | 0.272 | 0.430 | 0.394 | 0.375 |
| HistGB (section C) | 0.276 | 0.437 | 0.407 | 0.378 |
| LightGBM | 0.293 | 0.447 | 0.411 | 0.387 |
| **Ensemble** (mean of LightGBM, SVR, MLP, spline ridge, RF) | **0.295** | — | **0.427** | — |

Ensemble vs OLS ΔR² [+0.048; +0.062]; vs HistGB [+0.013; +0.027]. Set A (baseline only) is lower by ~0.02 throughout (LightGBM 0.268).

**Plateau.** All reasonable classes land at R² 0.24–0.29 in HS68 and ρ 0.39–0.43 in NHDF. The additive spline ridge already gets
most of the gain and transfers to NHDF as well as anything. Pairwise interactions and deep or tree models add little. The remaining 0.7 of
reliable variance is not in these features.

**Hypothesis tests repeated across classes** (CV R² lost by dropping a group, chromosome-bootstrap CI):

| dropped | spline ridge | random forest | LightGBM | MLP |
|---|---|---|---|---|
| size (counts + contact) | +0.004 [+0.001; +0.007] | +0.006 [+0.001; +0.012] | +0.007 [+0.000; +0.012] | +0.010 [−0.007; +0.023] |
| composition | +0.003 (n.s.) | +0.002 (n.s.) | +0.004 (n.s.) | −0.003 (n.s.) |
| TEAD1 share | −0.001 | −0.003 | −0.002 | −0.006 |
| TEAD1 loss | +0.000 | −0.002 | −0.004 | −0.008 |
| **whole distal block** | **+0.049** | **+0.041** | **+0.065** | **+0.040** |

* The distal landscape carries ~0.04–0.065 R² in every model class.
* Size contributes a small but consistent unique part. Composition and TEAD1 share never do. This is the step-7 conclusion, now model-class independent.
* LightGBM partial dependence has the same convex shape as the GAM: contact q75 −0.06, q95 −0.32; window count q75 −0.06, q95 −0.14;
  the HiChIP count is flat once contact is present.
