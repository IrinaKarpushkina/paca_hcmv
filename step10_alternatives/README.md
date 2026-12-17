# Step 10 — alternative explanations of the landscape effect (midterm feedback, 21.10.2026)

Scripts: `scripts/31_alternatives.py` (all tests), `scripts/32_robustness_figure.py` (backup-slide figure).
Computed locally (numpy only, OLS with HC3 SE, as in step 7) on the cached tables of steps 1–9.
Reference models: **Model 2** (`dRNA ~ log(1+n distal elements) + TEAD1 share + TEAD1 loss + promoter, length, class`,
6,426 genes, β = −0.224) and the **H1 contrast** (small TEAD1 tercile, 259 manyAlt vs 872 TEAD1-only, β = −0.246).
Full log: `results/report.txt`; all coefficients: `results/alternatives_summary.tsv`.

## 1. Expression level and LFC shrinkage — not an artefact
HS68 log2FC are DESeq2 `betaPrior` LFC (supp11): low-count genes are shrunk to zero, so a landscape–expression
correlation could fake the effect. It does not:
* landscape size barely tracks read depth (ρ(baseMean, n elements) = +0.10);
* + log10 baseMean: Model 2 −0.224 → **−0.204**; H1 −0.246 → **−0.248** (+ TPM: −0.258);
* within baseMean quartiles the slope is −0.17, −0.25, −0.14, **−0.26 (highest quartile, where shrinkage is negligible)**;
* NHDF, same HS68 features: unshrunk MLE LFC give the same slopes as apeglm (total 72 h −0.143 vs −0.142; TT 72 h −0.142 vs −0.140).
* Caveat: in NHDF, adding NHDF baseMean weakens the *binary* H1 contrast in TT-seq (all genes: −0.113 → −0.049, n.s.);
  the continuous Model 2 slope stays (−0.10…−0.14 in all four NHDF outcomes).

## 2. Permutation null
`log(1+n)` (or the manyAlt label) shuffled within baseMean-decile × gene-class strata, 2,000 permutations:
* Model 2: observed −0.224, null 95 % [−0.019; +0.052], p = 5e-4 (smallest possible);
* H1 contrast: observed −0.246, null 95 % [−0.127; +0.131], p = 5e-4.

## 3. Size vs composition — not collinear
r(log(1+n), TEAD1 share) = +0.10; VIF 1.3 and 1.4. Counted separately, both kinds of elements penalise:
non-TEAD1 −0.102 [−0.145; −0.059], TEAD1 −0.168 [−0.217; −0.119]; difference −0.066 [−0.142; +0.010], p = 0.09.

## 4. Clustering — the penalty counts independent loci, not super-enhancers
HiChIP-linked elements stitched at 12.5 kb (ROSE-style), clusters ranked by summed baseline activity, tangent cutoff:
14,157 clusters, 981 super-enhancer-like (SE); 2,158 genes contact an SE.
* + has SE: count −0.238, **SE +0.039 (n.s.)**; among genes with ≥ 4 elements SE genes fall *less* (+0.107 [+0.029; +0.185]);
* number of independent clusters −0.269, elements per cluster −0.033 (n.s.); elements and clusters together:
  elements −0.055 (n.s.), **clusters −0.209**.
So what adds up is the number of separate distal inputs. A super-enhancer collapse (BRD4/Mediator-type
vulnerability of SE genes) is **not** supported.

## 5. Sharing — private inputs carry the penalty
42 % of elements contact > 1 gene. Private elements −0.232 [−0.271; −0.193], shared elements −0.056 [−0.094; −0.018];
the more shared a gene's elements, the smaller its drop (+0.129). Competition of promoters for shared hubs is **not** supported.

## 6. Count vs total contact vs distance
n elements and total HiChIP contact are strongly correlated (ρ = 0.85) and predict equally (R² 0.181 vs 0.189).
Together with distance: count +0.122, **contact −0.222**, mean distance −0.139 (distance alone: 0.00).
The axis is the *amount of distal input*; count is its simplest proxy; at equal contact more distant input is worse.

## What this changes in the interpretation
The effect is not an expression/shrinkage artefact, not a property of super-enhancers and not competition
for shared hubs. It is an additive penalty per independent, gene-specific distal input — consistent with
step 7 ("losses add up rather than saturate").

Note on the figure: step-6 rows (left panel, blue) were fitted on 1,031 genes with complete covariates
(reference −0.234 there); the black reference row is on all 1,131 genes (−0.246).
