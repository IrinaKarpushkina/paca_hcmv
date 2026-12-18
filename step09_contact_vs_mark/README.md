# Step 9 — the element/expression paradox, contact vs mark, and locus figures

Scripts: `scripts/29_paradox.py` (stages `elements | contact | models | anchor | weak`) and
`scripts/30_locus_figures.py` (`b1 | b2`). Computed locally (WSL). Inputs: tables of steps 1–7,
GEO bigWigs of GSE254741, and the pooled H3K27ac HiChIP `.hic` files of GSE254737 (UI and HCMV,
`_data_local/geo/`, 1.6 and 1.2 GB). Gene groups are the ones fixed on 3 October
(`step02_buffering_model/results/gene_groups_for_H2.tsv.gz`). Statistics: OLS with HC3
standard errors (statsmodels), gene bootstrap for link-level models, Mann–Whitney tests.

**The paradox.** The distal elements of `smallTEAD1_manyAlt` genes fall *less* than those of other
TEAD1 genes (step 4: dAct −0.22 vs −0.48, ATAC +0.19), yet their RNA falls *more* (H1).

## The answer in one paragraph

The paradox is two separate facts that do not need a common cause. (1) The elements of
`manyAlt` genes look stable because they are **GC/CpG-richer**: after adjusting for GC and CpG
the difference in element loss disappears (+0.22 → +0.01). (2) Their RNA falls more because they
have **more elements**, as step 7 showed; how much each element loses is irrelevant to the gene's
RNA. One could imagine that the mark stays and only delivery through the contact weakens, but that is
**not** what separates the groups: `manyAlt` links lose *less* contact, not more. Contact change
is, however, a strong predictor of RNA change genome-wide, independent of anchor H3K27ac and
of landscape size, so it is a second, independent axis rather than the explanation of H1.

## Results

### V1 — sequence composition (explains the "stable elements" half)
| non-TEAD1 elements | manyAlt (n = 656) | other TEAD1 genes (n = 7,138) | p |
|---|---|---|---|
| GC | 0.531 | 0.492 | 8e-20 |
| CpG o/e | 0.266 | 0.213 | 7e-17 |
| dAct | −0.22 | −0.48 | 8e-14 |

| model for the manyAlt difference | dAct | dATAC | dK27 |
|---|---|---|---|
| raw | +0.218 [+0.156; +0.280] | +0.175 | +0.261 |
| + GC, GC², CpG | **+0.013 [−0.035; +0.062]** | −0.038 | +0.065 |
| + baseline ATAC/K27 (V4) | +0.025 [−0.018; +0.069] | −0.005 | +0.055 |
| GC-matched sets (0.02 bins, 656 per side) | +0.045 [−0.018; +0.114] | −0.010 | +0.085 |

All elements of the gene (TEAD1 elements included), `manyAlt` vs `TEAD1_only`: +0.55 raw,
+0.26 after GC, +0.10 after GC + baseline signal — the remainder is the TEAD1-element composition
of `TEAD1_only` genes, whose elements lose TEAD1 itself.

### V2 — contact, not mark (priority test)
Per link: raw contacts in a 3×3 pixel neighbourhood (30 × 30 kb) around the TSS-bin × element-bin
pixel at 10 kb, per million cis contacts within 2 Mb. Sanity check: ρ = 0.82 with FitHiChIP `cc`.
Totals HCMV/UI = 1.07. Median link Δcontact −0.38 log2 (links were selected as UI loops, so part of
this is regression to the mean; baseline contact is in every model).

| group | links | median Δcontact (link) | gene-level Δcontact | median dAct | median ΔRNA |
|---|---|---|---|---|---|
| TEAD1_only | 3,318 | −0.23 | −0.12 | −0.95 | −0.02 |
| smallTEAD1_manyAlt | 1,176 | **−0.14** | **+0.13** | −0.35 | −0.19 |
| other | 30,913 | −0.42 | −0.19 | −0.80 | −0.18 |

* `manyAlt` vs `TEAD1_only`, link level, adjusted for distance and baseline contact: +0.034
  [gene bootstrap −0.021; +0.084]. **The `manyAlt` links do not lose more contact.**
* In the H1 contrast, adding gene Δcontact does not remove the effect (−0.10 → −0.14); adding
  landscape size does (−0.04).
* **Genome-wide, Δcontact predicts ΔRNA** (6,426 genes, step-7 covariates): +0.27 [+0.22; +0.32]
  per log2, while the mean dAct of the same elements is ≈ 0 (−0.05, n.s.). ΔRNA by decile of
  Δcontact: −0.32 (lowest) → +0.10 (highest).
* **Anchor control.** HiChIP here is H3K27ac-based, so contact tracks anchor acetylation
  (element dK27 +0.21, promoter dK27 +0.20 per log2; R² 0.39 with distance). The residual contact
  after removing both anchors still predicts ΔRNA: **+0.30 [+0.23; +0.37]**, with landscape size
  next to it unchanged (−0.22 [−0.26; −0.17]). Residual contact does not differ between `manyAlt`
  and `TEAD1_only` (+0.07 vs +0.12, p = 0.12).
* Caveat: direction is not established — transcription itself can stabilise enhancer–promoter
  contacts. Only the pooled `.hic` was used; per-replicate validPairs (3 + 3) are on GEO.

### V3 — many weak vs few strong
| group | median n elements | predicted Σ abc × dAct | share of elements with a sub-threshold drop (0 > dK27 > −1) | ΔRNA |
|---|---|---|---|---|
| TEAD1_only | 2 | −0.95 | 0.00 | −0.02 |
| smallTEAD1_manyAlt | 4 | −0.34 | 0.50 | −0.19 |

The element-based prediction is three times smaller for `manyAlt`, and within groups it does not
predict ΔRNA (ρ ≈ 0). Half of their element decreases fall below the DiffBind call (|FC| ≥ 2), but
that share does not predict ΔRNA (−0.01); the **number** of elements does (−0.046 per element) and
absorbs the group effect (−0.15 → −0.03). The weak decreases are not "lost in noise and adding up";
the count of inputs matters regardless of their measured change.

### V4 — selection / regression to the mean
Changes regress on baseline (ρ(dK27, baseline K27) = −0.37), and `manyAlt` elements start with
lower ATAC. Adjusting for baseline ATAC/K27 on top of GC leaves +0.025 (n.s.) for non-TEAD1 elements.
The element LFCs are the authors' DiffBind values without replicates, so the GC dependence may be
partly technical; it affects the "stable elements" half only.

## Figures

* **B1** `results/fig_B1_locus_1_OLFML3_vs_COL16A1.png` (slide), `_2_PTK7_vs_RECK`, `_3_APOBEC3C_vs_RGS2`
  (backup). OLFML3 (`manyAlt`): 5 elements, median ΔAct +0.13, Δcontact −0.16, ΔRNA −3.88 (exons −3.0).
  COL16A1 (`TEAD1_only`): 2 TEAD1 elements, ΔAct −1.01, Δcontact −1.47, ΔRNA −3.10.
  Candidates and criteria: `results/locus_candidates.tsv` (C1S was dropped: GENCODE and refGene TSS
  differ by 70 kb). Drawn with matplotlib + pyBigWig instead of pyGenomeTracks so that arcs carry the
  per-link `.hic` counts on one scale for UI and HCMV.
* **B2** `results/fig_B2_state_vs_number.png`: x = ΔRNA. Mean ΔAct of elements: slope +0.058
  [+0.046; +0.069], ρ = +0.09; log(1 + n elements): slope −0.131 [−0.145; −0.116], ρ = −0.18
  (standardised +0.10 vs −0.20 SD per log2). The state of the inputs carries a weak signal, the number
  of inputs twice as much; in the multivariable models (step 7, V2 here) mean ΔAct is n.s. next to landscape size.
* **B3** (schematic: one tax per contact, −0.035 × n) is to be drawn by hand.

## Corrections to earlier steps

* Step 7 README said accessibility at non-TEAD1 elements "barely changes". Step 8 (stage 2a)
  shows accessibility moves from distal elements to promoters (ATAC distal −0.58, promoters
  +0.36…+0.44); the sentence is corrected there.

## Files
| file | content |
|---|---|
| `report_elements.txt`, `V1_composition.tsv` | V1/V4 |
| `report_contact.txt`, `report_models.txt`, `report_anchor.txt` | V2 |
| `links_contact.tsv.gz` | 36,514 links with raw/KR contacts UI/HCMV and Δcontact |
| `genes_contact.tsv.gz` | gene table of step 7 + gene-level contact change |
| `V2_*.tsv` | group tables, ΔRNA by Δcontact decile |
| `report_weak.txt`, `V3_weak_vs_strong.tsv`, `genes_predicted_loss.tsv.gz` | V3 |
| `locus_candidates.tsv`, `fig_B1_*`, `fig_B2_*` | part B |
