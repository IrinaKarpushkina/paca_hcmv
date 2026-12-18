# Hypotheses, second batch: H7.1 and H7.2 (4 Nov 2026)

Computed on Irina's machine: `step11_nonlinear/scripts/h_hyp_batch2.py`, log `results/report_hyp_batch2.txt`.
The motifs were found with Vadim's step-5 scanner (the same HOMER matrices, ±150 bp around the centre); the script was rewritten so that it does not overwrite the step-5 report.
The cache sits in `_data_local/cache/element_motifs_step11.tsv.gz`. The continuous TEAD1 signal is the mean BPM over ±250 bp from the GEO bigWig files (2 + 2 replicates), cached in
`_data_local/cache/element_TEAD1_cont_step11.tsv.gz`. It agrees with DiffBind at peaks (ρ = 0.93), and the replicates are consistent (r = 0.69).
The element-level models were built on all 44,012 active elements, with adjustment for GC, GC² and baseline ATAC/H3K27ac.
Hypothesis labels (H = hypothesis) are the ones defined in `literature_hypotheses.md`.

## 0. The TEAD1 peak threshold is arbitrary: binding and its loss form a continuum

| decile of baseline TEAD1 signal | fraction with a peak | median ΔTEAD1 (cont.) | median dAct |
|---|---|---|---|
| 1 (lowest) | 0.01 | +0.27 | −0.04 |
| 2 | 0.02 | −0.12 | −0.33 |
| 3 | 0.05 | −0.37 | −0.50 |
| 4 | 0.20 | −0.61 | −0.65 |
| 5 | 0.62 | −0.85 | −0.77 |
| 10 (top) | 1.00 | −2.16 | −1.21 |

Elements "without TEAD1" from deciles 2–4 also lose TEAD1 and activity, smoothly, with no jump at the threshold. This directly confirms part of the explanation for R2:
the binary "TEAD1 / non-TEAD1" split cuts a single continuous axis in two.

## H7.1. Do composite TEAD+AP-1 elements without a peak behave like TEAD1 elements? **No: AP-1 decides, and it protects**

Difference from the "neither TEAD nor AP-1" class (adjusted for GC, GC² and baseline signal), 95% CI:

| class | n | dAct | dH3K27ac | dATAC | ΔTEAD1 cont. |
|---|---|---|---|---|---|
| TEAD1 peak | 25,350 | −0.04 | **−0.12** | +0.05 | **−0.86** |
| composite TEAD+AP-1, no peak | 921 | **+0.08** [+0.04; +0.12] | −0.08 | **+0.24** | −0.09 |
| TEAD motif only, no peak | 1,810 | **−0.14** [−0.16; −0.11] | −0.06 | **−0.21** | −0.13 |
| AP-1 only, no peak | 6,457 | **+0.14** [+0.12; +0.16] | −0.06 | **+0.34** | +0.02 |

* Composite elements without a peak barely lose TEAD1 (−0.09 against −0.86 at peaks) and hold up better than neutral elements. They do not resemble TEAD1 elements:
  the "peak − composite" difference in dAct is −0.12, p = 4e-9. **H7.1 is rejected.**
* **AP-1 protects**, and it does so only through accessibility (ATAC +0.24…+0.34). A TEAD motif without AP-1 is, on the contrary, vulnerable (ATAC −0.21).
  This agrees with step 4 (AP-1 elements are resistant) and with the stress activation of AP-1 during infection. The Zanconato model (TEAD and AP-1 in one complex)
  does not work here the way it does in cancer cells: during infection AP-1 keeps the element open even without TEAD1.
* **A key observation for the "general tax":** H3K27ac falls by almost the same amount in every class (the differences are only −0.06…−0.12 relative to neutral elements,
  against an overall drop of about −0.6…−1.3), whereas accessibility depends strongly on the TF. So **TFs determine whether an element stays open,
  but they do not rescue its acetylation**. Acetylation (that is, coactivator output, p300/CBP) falls almost uniformly. This is exactly what is expected under a general
  limitation of coactivators, and it explains why the composition of the input does not matter for gene expression: what matters is acetylated output, and that falls for everyone.

## H7.2. If the threshold is replaced by continuous TEAD1, does composition start to affect the gene? **No, but the TEAD1 axis is measured better**

Gene features (ABC-weighted over the HiChIP links): continuous TEAD1 load (`cT_load`), continuous TEAD1 loss (`cT_loss`),
and the shares of composite and AP-1 elements in the input.

| outcome | size `l_sum_cc` | TEAD1 loss: peaks → continuous | TEAD1 load | composite share | AP-1 share | binary TEAD1 share |
|---|---|---|---|---|---|---|
| HS68 | −0.122 → −0.127 | +0.06 → **+0.16** | +0.06 | +0.15 n.s. | +0.03 n.s. | +0.02 n.s. |
| NHDF total 72 h | −0.088 → −0.098 | +0.10 → **+0.19** | +0.06 | +0.21 n.s. | −0.05 n.s. | −0.02 n.s. |
| NHDF TT 72 h | −0.127 → −0.135 | +0.08 → **+0.15** | +0.05 | +0.13 n.s. | −0.04 n.s. | −0.05 n.s. |
| NHDF TT 96 h | −0.104 → −0.115 | +0.11 → **+0.23** | +0.07 | +0.06 n.s. | −0.05 n.s. | −0.05 n.s. |

Out of sample (CV with held-out chromosomes), the R² gain from all the continuous composition features on top of size, the covariates and the shape of activity:
HS68 OLS +0.000 [−0.002; +0.002], GBM +0.001 [−0.002; +0.004]; NHDF TT72 OLS +0.002 (n.s.), GBM +0.007 [+0.001; +0.011].

* **TEAD1 loss measured continuously is a stronger predictor**: β is 2–2.5 times larger than for the peak-based `dT_dist`, in all five datasets.
  The paper's mechanism is even stronger than it looked.
* **The composition shares (composite, AP-1, binary TEAD1 share) have no effect**, either in sample or out of sample. The penalty for size does not change. **R2 is robust to the choice of threshold.**
* The small positive "TEAD1 load" at equal loss may mean that genes with strong TEAD1 binding lose relatively less.
  The effect is small and worth re-checking.

## Summary of the second batch

1. The TEAD1 threshold is arbitrary: binding and its loss are continuous. But even with a continuous measure, the composition of the input has no effect on the gene.
2. Composite elements do not behave like TEAD1 elements; what holds them is AP-1. AP-1 preserves accessibility but **not** acetylation.
3. **Acetylation falls almost uniformly across all classes of element.** This is the element-level counterpart of the general tax (k ≈ 0.5 from the first batch)
   and, in my view, the strongest argument for coactivator limitation that can be obtained from these data.
4. Continuous TEAD1 loss is the best predictor for the paper's axis. It is worth using in the final model instead of the peak-based `dT_dist`.

Next candidates: the PWM check of GABPA/YY1 (from H1.1); scRNA HFF (dose–response); PRO-seq Ball 2022 (elongation vs initiation).
