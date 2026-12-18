# Hypotheses, first batch: results (4 Nov 2026)

Computed on Irina's machine: `step11_nonlinear/scripts/g_hyp_batch1.py`, full log `results/report_hyp_batch1.txt`,
gene table `results/genes_hyp_batch1.tsv.gz`. The packages (scipy 1.15.3, statsmodels 0.14.6, scikit-learn 1.7.2, twobitreader) were installed offline
from `_data_local/wheels/`, because PyPI is unreachable from that machine. Hallmark v7.0 sits in `_data_local/ext/`.
Models: OLS with HC3, model-2 covariates (logTPM, CpG o/e, gene length, promoter ATAC/H3K27ac, class, distal and promoter TEAD1 loss).
"Input size" = `l_sum_cc` (log of the total baseline HiChIP contact) and `ln_win` (log(1+n) of elements in a ±100 kb window).
Hypothesis labels (H = hypothesis) are the ones defined in `literature_hypotheses.md`.

## H1.1. Does promoter class modulate the penalty? Partly: yes for the GABPA/YY1 motifs, no for CpG

| modifier | HS68 | NHDF (4 outcomes) |
|---|---|---|
| CpG o/e (continuous) × size | ≈ 0 (n.s.) | ≈ 0 in all of them |
| CGI promoter × window | −0.06 (n.s.) | **−0.07…−0.11** (significant in 3 of 4): CGI genes pay *more* |
| **GABPA/YY1 motif** × window | **+0.19 [+0.10; +0.27]**, p = 2e-5 | **+0.10…+0.17**, significant in all 4 |
| GABPA/YY1 motif × contact | +0.08 [+0.03; +0.13] | +0.04…+0.10 (significant in 3 of 4) |

Taken as separate subgroups, the window slope is +0.02 (n.s., n = 1,264) for promoters **with** GABPA/YY1 and −0.15 for those **without**.
Across CpG quartiles the contact penalty even grows towards high CpG (−0.15 → −0.20).

**Conclusion.** The Bergman mechanism (built-in GABPA/YY1 activators make a promoter insensitive to enhancers) **is confirmed**: at such promoters
the penalty for the number of nearby enhancers essentially disappears, and it does so in HS68 and in all four NHDF datasets. But CpG content is a **poor** proxy for this class:
CGI promoters fall less overall (the main CpG effect is positive), yet per unit of distal input they pay as much or more.
Caveat: the motifs were found by a simple consensus k-mer search in −250…+50 around the TSS (20% of promoters). A PWM scan (FIMO/HOMER) is needed to confirm this.

## H-identity. Is the penalty just a marker of "identity genes"? By Hallmark, no

* Genes in the top quartile of contact are enriched for EMT (5.0% vs 1.3%), TGF-β, TNFα/NF-κB and hypoxia, i.e. for the fibroblast programme, as expected.
* But adding the 47 Hallmark sets as fixed effects barely changes the penalty: in HS68 contact goes from −0.122 to **−0.115**, window from −0.118 to −0.103.
  The same holds in NHDF (−0.088 → −0.081; TT72 −0.127 → −0.119), even though R² rises by 0.05.
* For genes that belong to no Hallmark set at all (69%, n = 4,304) the penalty is the same: −0.115. Excluding EMT, TGF-β, IFN or TNFα changes nothing.

**Conclusion.** The penalty is not explained by membership in known programmes. Caveat: Hallmark covers 31% of genes and is coarse.
GO/fibroblast sets and tissue specificity (GTEx τ) are not accessible from that machine; they are worth adding if a source can be found.

## H1.2. The multiplicative saturating form: better than linear, and k matches the H3K27ac drop

Model: ΔRNA = Xb + log2[(1 + k·r)/(1 + r)], r = E/(c·P). Here E is the total contact, P the promoter activity √(H3K27ac·ATAC), and k the fraction of the output
that a unit of enhancer input retains.

| outcome | AIC: linear log(1+n) | linear log contact | saturating, E/P | saturating, without P | k (with P) | k (without P) |
|---|---|---|---|---|---|---|
| HS68 | −109 | −173 | −191 | **−258** | **0.50** | 0.21 |
| NHDF total 72 h | −627 | −655 | −660 | **−704** | 0.64 | 0.32 |
| NHDF total 96 h | −138 | −175 | −181 | **−221** | 0.61 | 0.30 |
| NHDF TT 72 h | −1186 | −1284 | −1333 | **−1369** | 0.46 | 0.30 |
| NHDF TT 96 h | −458 | −498 | −540 | **−557** | 0.53 | 0.35 |

* The saturating multiplicative form is **better than the linear one in all five datasets** (ΔAIC −18…−85 against the best linear form).
* **k ≈ 0.5 in HS68** (specification S1): each unit of enhancer input delivers about half of what it used to, i.e. log2 k = −1.0.
  **Correction of 5 Dec 2026 (step 16, A1.5).** The earlier wording — "this is almost exactly the median H3K27ac drop at distal elements
  (−0.91 log2), two independent quantities converging" — **has been withdrawn**. Reasons:

  1. k depends on the specification more than on the data: in HS68, S1 gives 0.50 [0.45; 0.55], S2 (no normalisation to the promoter, the best by AIC) 0.21 [0.08; 0.33],
     S3 (ABC) 0.58 [0.53; 0.63]. Across the five datasets in S1, k = 0.46–0.64.
  2. The asymptote is barely observed: in S1 only 5% of genes have r > 4, in S2 only 0.1%, so k is an extrapolation rather than a measured quantity.
  3. The value −0.91 for H3K27ac is not absolute: under BPM normalisation to the host genome, only the difference between classes is identifiable, and the
     robust value is **−0.77 [−0.81; −0.73]** relative to the other promoters (which corresponds to k = 0.59 and does **not** fall inside the CI for k from S1).

  Details and the table of fits are in `step16_coactivator_competition/README.md` § 3.2–3.3, `results/a1_k_fits.tsv`.
* But normalising to the measured promoter activity **makes the model worse**: the AIC is better everywhere without P. The Bergman-style "enhancer / promoter" ratio
  is not supported with our proxy for promoter strength. The likely reason is that promoter H3K27ac·ATAC reflects the promoter's own strength poorly,
  and besides, those quantities are already among the covariates. In that case k = 0.2–0.35, i.e. saturation sets in at a larger drop.

## H1.3. A single global k? For composition almost yes; for TEAD1 loss and CGI no

| split (HS68) | k₀ / k₁ | LR p | NHDF TT72 |
|---|---|---|---|
| TEAD1 element present (no / yes) | 0.29 / 0.50 | 0.04 | 0.25 / 0.46, p = 0.07 |
| E-box share ≤ / > median | 0.56 / 0.46 | 0.001 | 0.50 / 0.44, p = 0.03 |
| AP-1 share ≤ / > median | 0.51 / 0.49 | 0.49 | 0.47 / 0.45, p = 0.4 |
| **TEAD1 loss ≤ / > median** | **0.65 / 0.43** | **2e-11** | 0.60 / 0.41, p = 7e-9 |
| **CGI promoter no / yes** | **0.61 / 0.31** | **5e-12** | 0.51 / 0.35, p = 2e-4 |

* **The composition of the input barely changes the tax.** AP-1 does not change it at all, E-box changes it slightly (k 0.56 vs 0.46), the presence of a TEAD1 element weakly,
  and the genes *without* TEAD1 are a small group (n ≈ 665).
* **TEAD1 loss amplifies the tax:** where TEAD1 is lost more strongly, enhancers retain 43% of their output instead of 65%. The two axes (TEAD1 and the general tax)
  compound on one and the same enhancer input rather than running in parallel.
* **CGI promoters lose more per unit of input** (k 0.31 vs 0.61), which agrees with H1.1 and contradicts the naive "CpG = insensitive".

## Summary of the first batch

1. The best-supported picture is that of a **general multiplicative tax on enhancers**: the saturating form beats the linear one in 5/5 datasets.
   The estimate of k does depend on the specification (0.21–0.58 in HS68; 0.46–0.64 across the five datasets in S1), and the coincidence "k ≈ 0.5 = 2^(−0.91)"
   has been withdrawn as independent confirmation (see the correction under H1.2 and step 16 § 3.2–3.3).
2. **Promoter protection exists, but it is specific**: it comes from GABPA/YY1-like promoters (as in Bergman), not from CpG in general.
3. **The penalty is not a marker of known gene programmes** (Hallmark).
4. **The tax does not depend on the composition of the input but is amplified by TEAD1 loss**, i.e. the paper's mechanism and our tax act on the same channel.

Worth testing next: a PWM scan for GABPA/YY1/NRF1/SP/ETS instead of k-mers; GO/tissue specificity, if we find a source;
the second batch (H7.1/H7.2 — composite TEAD+AP-1 elements and continuous TEAD1).
