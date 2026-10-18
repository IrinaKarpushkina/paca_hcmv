# Midterm presentation: slide plan and figures

Talk: 3–5 min (Tue 20 or Thu 22 Oct 2026). Required content: background & motivation, research question, data and initial inspection, planned analyses, preliminary results, next steps. Plan: 8 slides, ~4.5 min, at most one figure panel per slide.

Figures in `figures/`:
- `old_*` — single panels cropped from the step 1–2 figures, without annotations;
- `new_*` — redrawn with large fonts from steps 21–22 (`vadim_step3_nhdf_external/`);
- `new_step27_*`, `new_B1_*`, `new_B2_*` — steps 7 and 9 (`vadim_step7_h1_mechanism/`, `vadim_step9_contact_vs_mark/`);
- `backup_*` — for Q&A.

## Main slides

| # | Slide title | Figure | On-slide content | Speaker, time |
|---|---|---|---|---|
| 1 | Pre-existing regulatory landscape and loss of TEAD1-dependent expression in HCMV-infected fibroblasts | — | Irina Karpushkina, Vadim Gvozdev | 5 s |
| 2 | Background & research question | — | **Background:** HCMV infection reduces TEAD1 binding, chromatin accessibility and Hippo–YAP–TEAD target expression in fibroblasts (Sayeed et al., eLife 2024). TEAD1-linked genes also have active enhancers without TEAD1.<br>**Question:** at the same loss of TEAD1 binding, does the TEAD1-free regulatory landscape change how much a gene's expression drops? Which changes reproduce in independent data, including newly synthesized RNA?<br>**Hypothesis H1:** non-TEAD1 elements buffer the loss | Irina, 35 s |
| 3 | Data & initial inspection | `new_nhdf_pca_total.png` | **HS68**, 48 hpi (GSE254741): RNA-seq, ATAC-seq, TEAD1 & H3K27ac ChIP-seq, H3K27ac HiChIP. We reproduced 12 computational panels of the paper; 20/20 control counts match.<br>**NHDF** (GSE284780/1): mock vs infected, 72 h (2+2) and 96 h (4+4); TT-seq (1-h 4sU label) + total RNA from the same samples. 24/24 count files present; HCMV reads 31–64% in infected vs ≤0.3% in mock; PC1 = infection (75%) | Irina, 45 s |
| 4 | Approach | `old_s4D_tead1_share.png` | Element = ATAC ∩ H3K27ac peak, >2.5 kb from TSS → linked to a gene by a HiChIP loop: 44,012 elements, 36,514 links, 6,264 TEAD1-linked genes. The TEAD1 share of a gene's input varies widely (median 0.81).<br>OLS: ΔRNA ~ ΔTEAD1 × non-TEAD1 input + promoter covariates.<br>NHDF: DESeq2 per time and fraction, fgsea, limma-voom fraction × infection, transfer of HS68 gene groups | Vadim, 35 s |
| 5 | Result 1 (HS68): no buffering — a liability | `new_step27_landscape_liability.png` | At equal TEAD1 loss, genes with a large non-TEAD1 landscape drop **more** (interaction +0.043, p = 0.004; −0.27 log2FC when TEAD1 input is small).<br>What matters is the **size** of the distal input, not its composition: −0.035 log2 per element; TEAD1 share n.s. (+0.03); extreme deciles differ by −0.98 log2.<br>Requires physical contact (±100 kb window: p = 0.6) | Vadim, 55 s |
| 6 | Result 2: infection response reproduces in NHDF | `new_consistency_HS68_vs_NHDF_total96.png` | Spearman ρ = 0.70–0.77 (total RNA), 0.54–0.57 (TT-seq); 90–98% of HS68 DEGs change in the same direction; only 2–7 discordant.<br>YAP signature NES ≈ −2.4 in all five datasets.<br>TEAD1, CTGF, CYR61 also drop in newly synthesized RNA | Irina, 35 s |
| 7 | Result 3: the landscape effect transfers to NHDF | `new_h2_transfer_forest.png` | Gene groups fixed in HS68 before looking at NHDF.<br>Extra drop: HS68 −0.27; NHDF total −0.16 (72 h) → −0.24 (96 h).<br>At 72 h TT-seq = total → the difference is already present at synthesis. By 96 h total diverges further (TT − total +0.11, p = 0.01) → plus accumulation.<br>Positive control (EMT / adhesion / NF-κB genes) ≈ −1 log2FC everywhere | Vadim, 45 s |
| 8 | Number of inputs, not their state — and next steps | `new_B1_locus_OLFML3_vs_COL16A1.png` | OLFML3: 5 elements that hold (ΔAct +0.13) and keep contact (−0.16), yet RNA −3.9. COL16A1: 2 TEAD1 elements lost (−1.0), RNA −3.1.<br>Elements of many-input genes look stable only because they are GC-richer (difference +0.22 → +0.01 after GC). Their contacts are not lost more either.<br>**Next:** physical cause of the per-input tax (p300/BRD4/Pol II, spike-in H3K27ac); per-replicate HiChIP.<br>**Caveats:** element LFCs without replicates; NHDF chromatin not measured | both, 30 s |

## Backup slides

| Likely question | Figure |
|---|---|
| Which covariates are in the model? | `old_s6A_model_coefficients.png` |
| Is the effect the same across TEAD1-input tertiles? | `old_s7_strata_full.png` |
| Is it just a functional gene class? | `old_s11_enrichment.png` |
| Control: genes without distal TEAD1 | `old_s6D_control_noTEAD1.png` |
| TT-seq vs total genome-wide | `backup_TT_vs_total_96h.png` |
| All fgsea gene sets | `backup_fgsea_NES_full.png` |
| NHDF library QC | `backup_nhdf_library_qc.png` |
| How elements were selected | `old_s4A_element_funnel.png` |
| State vs number of inputs (B2) | `new_B2_state_vs_number.png` |
| Second locus example | `backup_B1_locus_PTK7_vs_RECK.png` |
| Is the global H3K27ac drop a normalisation artefact? | step 8 table: distal −0.91 vs promoters −0.14 (`vadim_step8_normalisation/README.md`) |
| Old Result 1 panel | `old_s6B_dRNA_vs_TEAD1_loss.png` |
