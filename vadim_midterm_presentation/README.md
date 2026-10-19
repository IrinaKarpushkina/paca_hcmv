# Midterm presentation: slide plan (v3, 19 Oct 2026)

Talk: 3–5 min (Tue 21 or Thu 23 Oct — confirm). Required content: background & motivation, research question, data and initial inspection, planned analyses, preliminary results, next steps. Every member presents and answers questions.
Plan: 10 slides, ~4 min 50 s, one figure panel per slide. Previous plan: `README_previous_plan.md`.

**New in v3**
- The regression is shown explicitly (slide 5) and built up across slides: each data/approach slide carries a **corner tag** saying which model term it feeds ("→ ΔTEAD1_dist").
- The story ends on the mechanism (number of inputs, not their composition or state), not on the NHDF transfer.
- Illustrative figures (schematics, locus tracks) next to the statistical ones. Figures still to build are marked **[BUILD]**.

## The two models (for slides 5 and 7)

**Model 1 — test of the buffering hypothesis (step 2).** OLS, HC3 errors, 6,264 genes with ≥1 TEAD1 element linked by a HiChIP loop:

ΔRNA = β₁·ΔTEAD1_prom + β₂·TEAD1_prom + β₃·ΔTEAD1_dist + β₄·log(1+A_TEAD1) + β₅·log(1+A_nonTEAD1) + β₆·I(A_nonTEAD1>0) + **β₇·ΔTEAD1_dist × log(1+A_nonTEAD1)** + β₈·ΔA_nonTEAD1 + covariates(log2 TPM, ATAC_prom, H3K27ac_prom) + ε

- ΔRNA: log2FC HCMV/mock of the gene.
- ΔTEAD1_dist: change of TEAD1 binding at the gene's distal TEAD1 elements (ABC-weighted).
- A_TEAD1, A_nonTEAD1: distal input = Σ (element activity × HiChIP contact) over linked elements with / without TEAD1.
- **Reading:** ΔTEAD1_dist > 0 means "losing TEAD1 lowers RNA". Buffering means this dependence gets **weaker** when A_nonTEAD1 is large, i.e. **β₇ < 0**. We get **β₇ = +0.043 (p = 0.004)** — the opposite.

**Model 2 — what actually predicts the drop (step 7).** 6,426 genes with ≥1 distal link:

ΔRNA = **β·log(1 + n distal elements)** + γ₁·ΔTEAD1_dist + γ₂·ΔTEAD1_prom + covariates(log2 TPM, promoter CpG o/e, gene length, ATAC_prom, H3K27ac_prom, gene class) + ε

- **β = −0.225 [−0.268; −0.183]** (≈ −0.035 log2 per element). Replacing it with the TEAD1 share of the input: +0.028, n.s.

## Corner tags (how the data become model terms)

| Slide | Corner tag |
|---|---|
| 2 | outcome **ΔRNA** |
| 3 | RNA-seq → **ΔRNA**; TEAD1 ChIP → **ΔTEAD1_prom, ΔTEAD1_dist**; NHDF → second outcome (TT-seq, total) |
| 4 | ATAC ∩ H3K27ac → elements → **A_TEAD1, A_nonTEAD1, n elements**; HiChIP → link + contact weight; promoter signal → covariates |
| 5 | full Model 1, term **β₇** highlighted |
| 6 | **β₇ = +0.043** |
| 7 | Model 2, term **log(1+n)** highlighted |
| 8 | **ΔA_nonTEAD1** (state of the elements) — does not explain the drop |
| 9 | same model, outcome = NHDF ΔRNA |

## Main slides

| # | Slide title | Figure | On-slide content | Speaker, time |
|---|---|---|---|---|
| 1 | Pre-existing regulatory landscape and loss of TEAD1-dependent expression in HCMV-infected fibroblasts | — | Irina Karpushkina, Vadim Gvozdev | Irina, 5 s |
| 2 | Background & hypothesis | **[BUILD] F1** buffering schematic (left half only) | **Background:** HCMV infection reduces TEAD1 binding, H3K27ac, looping and YAP/TEAD-target expression in fibroblasts (Sayeed et al., eLife 2024).<br>**Observation:** TEAD1-linked genes also have active enhancers without TEAD1.<br>**H1 (buffering):** at equal TEAD1 loss, genes with a large TEAD1-free landscape should drop **less**.<br>*Corner tag: outcome ΔRNA* | Irina, 30 s |
| 3 | Data & initial inspection | `new_nhdf_pca_total.png` | **HS68**, 48 hpi (GSE254741): RNA-seq, ATAC, TEAD1 & H3K27ac ChIP, H3K27ac HiChIP. Reproduced 12 panels of the paper; 20/20 control counts match.<br>**NHDF**, 72/96 hpi (GSE284780/1): TT-seq (RNA made in the last hour) + total RNA from the same 12 samples. HCMV reads 31–64 % in infected vs ≤0.3 % in mock; PC1 = infection.<br>*Corner tag: RNA-seq → ΔRNA; TEAD1 ChIP → ΔTEAD1; NHDF → second outcome* | Irina, 30 s |
| 4 | From peaks to a gene's regulatory landscape | `new_F2_locus_to_model_terms.png` (F2, draft — check layout) | Element = ATAC ∩ H3K27ac peak, >2.5 kb from TSS; linked to a gene by a HiChIP loop → 44,012 elements, 36,514 links, 6,264 TEAD1-linked genes.<br>Each element is TEAD1 or non-TEAD1; its weight = activity × contact (ABC).<br>TEAD1 share of a gene's input varies widely (median 0.81).<br>*Corner tag: → A_TEAD1, A_nonTEAD1, n elements; promoter → covariates* | Vadim, 25 s |
| 5 | The model | **[BUILD] F3** formula with colour-coded terms | Model 1 (formula above), OLS with robust (HC3) errors.<br>Buffering ⇔ interaction **β₇ < 0**: the larger the TEAD1-free input, the weaker the dependence on TEAD1 loss.<br>Covariates: baseline expression and promoter state.<br>*Corner tag: β₇ highlighted* | Vadim, 40 s |
| 6 | Result 1: no buffering — the opposite | `old_s6B_dRNA_vs_TEAD1_loss.png` | **β₇ = +0.043 (p = 0.004)**: a large TEAD1-free landscape makes the drop **stronger**.<br>Where TEAD1 input is small: −0.27 log2FC [−0.41; −0.14] vs TEAD1-only genes at equal TEAD1 loss.<br>Robust to gene class; requires HiChIP contact (±100 kb window: n.s.).<br>*Corner tag: β₇ = +0.043* | Vadim, 30 s |
| 7 | Result 2: the number of inputs matters, not their identity | `new_F4_dose_response_v2.png` (F4); panel B of `new_step27_landscape_liability.png` in backup | Model 2: **−0.035 log2 per distal element**; TEAD1 share of the input n.s. (+0.03).<br>TEAD1 and non-TEAD1 elements cost the same (−0.060 vs −0.047). The penalty exists in genes with **no** TEAD1 at all.<br>Dose–response: median ΔRNA +0.08 (1 element) → −0.90 (13 elements).<br>Induced genes are not damped → infection removes pre-existing distal drive, not transcription in general.<br>*Corner tag: Model 2, log(1+n)* | Vadim, 40 s |
| 8 | Result 3: inputs fail even when they look intact | `new_B1_locus_OLFML3_vs_COL16A1.png` | **OLFML3:** 5 elements hold (ΔAct +0.13) and keep contact (−0.16), yet RNA −3.9.<br>**COL16A1:** 2 TEAD1 elements lost (−1.0), contact lost (−1.5), RNA −3.1.<br>Genome-wide: the state of the elements does not explain the drop; elements of many-input genes look stable only because they are GC-richer (+0.22 → +0.01 after GC). Their contacts are not lost more either.<br>H3K27ac loss is distal (−0.91) while promoters hold (−0.14) — not a normalisation artefact.<br>*Corner tag: ΔA_nonTEAD1 does not explain it* | Irina, 35 s |
| 9 | Result 4: reproduces in an independent model and in new RNA | `new_h2_transfer_forest.png` or step-7 panel C | Infection response: ρ = 0.70–0.77 (total), 0.54–0.57 (TT-seq); 90–98 % of HS68 DEGs same direction; YAP signature NES ≈ −2.4 in all 5 datasets.<br>Landscape penalty in NHDF (HS68 features, groups fixed before looking): TT-seq 72 h −0.19, total −0.13…−0.14 per log element.<br>Present already in RNA made within the last hour → acts at synthesis.<br>*Corner tag: same model, NHDF outcome* | Irina, 30 s |
| 10 | Conclusion & next steps | **[BUILD] F5** "enhancer tax" schematic (+ right half of F1) | **Conclusion:** TEAD1 loss is real and reproducible, but it is one of two axes. Infection taxes every distal input, so a gene's vulnerability scales with the number of enhancers it relies on (−0.035 log2 per element), not with which factor occupies them. A TEAD1-free landscape is a liability, not a reserve.<br>**But we don't know why:** the elements of many-input genes stay open, acetylated and in contact — yet the gene loses RNA. Something is no longer delivered through intact enhancers, and our data cannot see what.<br>**What we ideally need to do:** measure what is lost at intact enhancers — Pol II, p300 and BRD4 occupancy in infected fibroblasts, and spike-in H3K27ac to quantify absolute loss.<br>**What we CAN do:** (1) *How general is the law?* Single-cell HFF: does the penalty grow as infection progresses in individual cells? (2) *What is the tax?* If it is a shared, limited resource, weak sites and enhancers in crowded hubs should pay more — testable in our data. (3) *Can vulnerability be predicted?* ML model of ΔRNA from landscape features, trained on HS68, tested on NHDF. | both, 30 s |

Total ≈ 4 min 55 s.

## Figures

### Ready (in `figures/`)
| File | Use |
|---|---|
| `new_nhdf_pca_total.png` | slide 3 |
| `old_s4A_element_funnel.png`, `old_s4D_tead1_share.png` | slide 4 (fallback / backup) |
| `old_s6B_dRNA_vs_TEAD1_loss.png` | slide 6 |
| `new_step27_landscape_liability.png` | slide 7 (A dose–response, B size vs composition, C NHDF) |
| `new_B1_locus_OLFML3_vs_COL16A1.png` | slide 8 — the main illustrative figure: HiChIP arcs + ATAC/H3K27ac/TEAD1/RNA tracks, UI vs HCMV |
| `new_h2_transfer_forest.png`, `new_consistency_HS68_vs_NHDF_total96.png` | slide 9 / backup |
| `new_B2_state_vs_number.png` | backup: ΔRNA vs mean ΔAct (weak) and vs number of elements (strong) |
| `backup_B1_locus_PTK7_vs_RECK.png` | backup: second locus example |
| `new_track_TWIST2.png`, `new_profiles_Ebox_AP1_TEAD1.png`, `new_step24_motifs_TFs.png` | backup: TEAD1 → TWIST cascade, E-box vs AP-1 |

### To build (F1, F3, F5 by hand; F2/F4/F6 generated by `scripts/make_F2_F4_F6.py`)
| ID | What | How | For |
|---|---|---|---|
| **F1** | Two-panel concept: **left** — buffering hypothesis (TEAD1 enhancers lost, non-TEAD1 enhancers keep the gene up); **right** — what we found (every enhancer pays a tax, more enhancers = bigger loss). Show left on slide 2, reveal right on slide 10 | by hand (course style) or vector | 2, 10 |
| **F2** ✅ built (`new_F2_locus_to_model_terms.png`, draft) | Locus cartoon: promoter + 2 TEAD1 elements (orange) + 3 non-TEAD1 elements (blue), HiChIP arcs; each piece labelled with its model term (ΔTEAD1_dist, A_TEAD1, A_nonTEAD1, n, contact weight). The visual bridge from data to formula | by hand or matplotlib, ~20 min | 4 |
| **F3** | The formula of Model 1 with terms coloured as in F2; β₇ boxed, with the line "buffering ⇔ β₇ < 0" | slide text + colour | 5 |
| **F4** ✅ built (`new_F4_dose_response_v2.png`) | Dose–response as one large panel: median ΔRNA (IQR band) by decile of distal input, x-axis = median number of elements; OLFML3 and COL16A1 marked as points | code from `vadim_step7_h1_mechanism/results/genes_final.tsv.gz`, ~10 min | 7 (if panel A of the step-7 figure is too small) |
| **F5** | "Enhancer tax": gene with 1 enhancer vs gene with 6; the same small loss on every arc; total = −0.035 × n | by hand | 10 |
| **F6** ✅ built (`backup_F6_distal_vs_promoter.png`) | Bar chart: share of genome-wide signal in distal elements vs promoters, UI → HCMV, for H3K27ac and ATAC | code from `vadim_step8_normalisation/results/bpm_class_change.tsv`, ~10 min | backup ("is it normalisation?") |

## Backup slides

| Likely question | Figure / answer |
|---|---|
| Full coefficients of Model 1 | `old_s6A_model_coefficients.png` |
| Same effect across TEAD1-input tertiles? | `old_s7_strata_full.png` |
| Is it just a gene class (EMT, adhesion)? | `old_s11_enrichment.png`; penalty −0.157 outside the class vs −0.189 inside |
| Control: genes without distal TEAD1 | `old_s6D_control_noTEAD1.png` |
| Is the H3K27ac drop a normalisation artefact? | `backup_F6_distal_vs_promoter.png`; distal −0.91 vs promoters −0.14, housekeeping promoters −0.28; a per-library constant changes the intercept, not the slopes |
| Is it bigger dynamic range of enhancer-rich genes? | induced genes: slope ≈ 0 (−0.016, n.s.); repressed: −0.094 |
| Is it lost contacts? | contacts of many-input genes are lost **less** (−0.14 vs −0.23); adjusting for contact change does not remove the effect |
| Why do their elements look stable? | GC/CpG-richer; after adjustment +0.22 → +0.01 |
| Why do non-TEAD1 elements lose activity at all? | local spread of TEAD1 loss + TEAD1 → TWIST/PRRX1/TCF4 → E-box cascade: `new_track_TWIST2.png`, `new_profiles_Ebox_AP1_TEAD1.png` |
| TT-seq vs total genome-wide | `backup_TT_vs_total_96h.png` |
| All fgsea gene sets | `backup_fgsea_NES_full.png` |
| NHDF library QC | `backup_nhdf_library_qc.png` |
| Second locus example | `backup_B1_locus_PTK7_vs_RECK.png` |
| State vs number of inputs | `new_B2_state_vs_number.png` |
