# Step 12, test 1: does the penalty depend on the distance to the enhancers (hypothesis A, "loop extrusion", against D, "resource")

*4 November 2026, run on Ira's computer. Scripts `scripts/h_distance.py`, `scripts/h_distance2.py`; reports `results/report_distance*.txt`.*
Data: HiChIP HS68 links (step 9, 36 514 links, 6 995 genes), HS68 and NHDF responses (total and TT-seq, 72 and 96 h), model 2 covariates.

## 1. Link level: the further away the enhancer, the more contact is lost

Median change of contact (log2, raw / KR): <50 kb +0.17 / +0.29; 50–200 kb −0.22 / −0.01; 200–500 kb −0.50 / −0.22; >500 kb −0.82 / −0.39.
The slope is −0.46…−0.61 log2 per 10-fold distance and barely moves when we adjust for the change in H3K27ac and ATAC of the element itself.
This is the picture of weakened loop extrusion, as in SARS-CoV-2. **But:** the HiChIP is pooled, has no replicates and is tied to H3K27ac, and the shift in P(s)
could be technical (different library complexity). Only P(s) from ordinary NHDF Hi-C (GSE284783) can confirm it.

## 2. Gene level: every enhancer "costs" the same no matter how far away it is

* Counts by band (<50, 50–200, ≥200 kb): distant enhancers are no more expensive than close ones. far − near = +0.06 (HS68) and from −0.01 to +0.07 in NHDF. Hypothesis A predicted a minus sign.
* Log of the summed contact of close and of distant enhancers: the coefficients are equal in all 5 sets (the difference runs from −0.01 to +0.01).
* At a fixed input size, genes whose input is further away (contact-weighted) fall more (−0.10…−0.12 per 10×, in 4 of 5 sets).
  This effect is **carried entirely by the loss of contact** (dC_gene): once dC_gene is in the model the sign flips. With the band counts it disappears.

## 3. The main point: the loss of contact explains almost none of the penalty for input size

`l_sum_cc` without dC_gene / with dC_gene: HS68 −0.136 / −0.116; NHDF tot72 −0.102 / −0.087; tot96 −0.090 / −0.075; TT72 −0.139 / −0.123; TT96 −0.119 / −0.108.
Contact accounts for roughly 10–17% of the penalty. dC_gene itself strongly predicts the fall (+0.18…+0.32) but is almost uncorrelated with input size (r = −0.03).

## Conclusion

There are **two independent channels**:

1. **Architectural (A):** contacts are lost with distance, and genes that lost contact fall. This is a separate axis, not the penalty for size.
2. **The penalty for input size** depends almost not at all on distance or on the loss of contact. It fits **D** better
   (a global drop in the output of every enhancer: the pool of coactivators, Pol II) than it fits weakened loop extrusion.

What this means for the polymer model: it can explain the first channel, the loss of contact with distance, but **not our main penalty**.
The penalty needs a resource or saturation model (step 11, G1.2, k ≈ 0.5), not a polymer one.

## What next

* P(s) in NHDF Hi-C, mock and infected (GSE284783): if the P(s) slope is also steeper between 50 kb and 1 Mb, channel 1 is real and not a HiChIP artefact.
* Hi-C features (ΔE1, Δinsulation, viral contact) against the penalty: hypotheses C and D.
* Read-through (B): needs the NHDF TT-seq bigWigs.
