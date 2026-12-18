# Why composition doesn't matter but input size does: biological hypotheses (4 Nov 2026)

Literature retrieved from PubMed (DOIs linked). Numbers are from steps 6–11.

## 0. First, a correction to the premise: loops *do* matter

| What | Matters? | Evidence |
|---|---|---|
| TEAD1 share / motif composition of the distal input | **No** | step 7 (+0.03 n.s.), step 11 drop tests in all model classes |
| Per-element activity change (dAct) at the gene's elements | **Barely** | step 9 V3 ρ ≈ 0; mean dAct n.s. next to size |
| Loop *retention* label (called in HCMV or not) | Weakly, and doesn't explain size | steps 6–7 |
| **Total baseline contact** (H3K27ac HiChIP) | **Yes**, it is the main "size" term | step 10 §6, step 11 B |
| **Change in contact** | **Yes**, strongly | step 9: +0.30 per log2 after removing anchor H3K27ac; ΔRNA by contact decile −0.32 → +0.10 |

Loops also changed a lot: 57% of UI loops are not re-called in HCMV, and the median link Δcontact is −0.38 (part of that is regression to the mean).
So the puzzle is narrower. **The genome responds to how much distal input a gene has and to how its contacts change, but not to which TFs sit on
the inputs, nor to how much each input's own mark changes.**

## 1. A unifying model: a global, multiplicative decline of enhancer output

Bergman et al. 2022 measured 1,000 × 1,000 enhancer–promoter pairs and found that most enhancers activate all promoters by similar amounts, so
**enhancer and promoter strengths multiply** (R = 0.82). Housekeeping promoters carry built-in activator motifs (GABPA, YY1) and are
**less responsive** to distal enhancers ([doi:10.1038/s41586-022-04877-w](https://doi.org/10.1038/s41586-022-04877-w)).

If infection lowers the output of *all* distal enhancers by a similar factor, then roughly

  ΔRNA_gene ≈ (share of the gene's output that comes from distal input) × (global enhancer decline)

This model explains the main observations:
* **Composition irrelevant:** the decline is not TF-specific, so the TF identity of the inputs doesn't matter.
* **Size matters:** genes with more distal input depend more on enhancers, and step 7 shows losses add up.
* **Per-element dAct uninformative:** the gene feels the shared decline, and element-level LFC variation is largely noise/GC (step 9 V1, step 4).
* **CpG-rich promoters fall less** (CpG o/e β ≈ +0.96, the strongest covariate): they are the enhancer-insensitive class in Bergman.
* **Induced genes not penalised** (step 7: β ≈ 0): induction is promoter-/TF-driven (IRF/STAT, viral IE2), i.e. enhancer-independent.
* **Accessibility moves from enhancers to promoters** (step 8: ATAC distal −0.58, promoters +0.36…+0.44).

This answers your "enhancer-independent transcription?" question. Plausibly yes: infection shifts the cell from an enhancer-driven to a promoter-driven
regime, and genes are hit in proportion to how enhancer-dependent they were.

**Convexity** (step 11: the penalty sits in the top quartile) fits a nonlinear promoter response to falling input (e.g. a threshold or cooperative
recruitment), where genes that live on many inputs lose most.

## 2. Why would enhancer output fall globally? Candidate mechanisms

**H-a. Competition for shared coactivators and elongation factors.**
* An siRNA screen found the **Mediator complex** among the host factors HCMV needs ([Lee et al. 2019, doi:10.1128/mBio.01651-19](https://doi.org/10.1128/mBio.01651-19)).
* **CDK8** (Mediator kinase) is rate-limiting for HCMV replication ([Obergfäll et al. 2024, doi:10.3390/pharmaceutics16091238](https://doi.org/10.3390/pharmaceutics16091238)).
* **BRD4 / P-TEFb** are central to switching HCMV lytic transcription on ([Groves et al. 2021, doi:10.1073/pnas.2023025118](https://doi.org/10.1073/pnas.2023025118)).
* PRO-seq in infected HFF shows **minimal change in host Pol II initiation but increased pause release**, with effects depending on viral genome replication ([Ball et al. 2022, doi:10.3390/v14040779](https://doi.org/10.3390/v14040779)).

Viral genomes, which by 48 h are hundreds of copies with strong promoters, could soak up Mediator/BRD4/P-TEFb, the factors enhancers use to talk to promoters.
This is the resource idea, but **per input, not per hub**: step 10 shows super-enhancers and shared elements pay *less*, which argues against SE collapse or hub crowding.

**H-b. Viral genomes dock at active chromatin and dysregulate it locally.**
Rosencrance & Walsh 2025, the source of our NHDF data, used Hi-C + CUT&RUN and found that **viral genomes preferentially localize to highly euchromatic compartments,
further dysregulating host genes**. Microtubule forces on the nucleus (mechanotransduction) shape compartment contacts and viral–host interactions
([doi:10.1038/s41467-025-62921-5](https://doi.org/10.1038/s41467-025-62921-5)). Genes with large distal input sit in exactly those euchromatic regions,
so local coactivator depletion or physical displacement would hit them first. **Their Hi-C is unbiased Hi-C with viral–host contacts, which is
exactly the data polymer models need.** This is the best route back to your polymer-physics idea.

**H-c. A gene-identity confound (an alternative to any enhancer mechanism).**
Genes with many enhancers are typically cell-identity genes (fibroblast/ECM, signalling). Infection could repress that *program* through upstream signalling
(YAP/TAZ, TGF-β, SRF/MRTF, mechanotransduction) acting on their TFs. "Landscape size" would then mark gene type, not mechanism. This is the most
important alternative to rule out, and our models don't include pathway/identity covariates (only a binary class).

## 3. Why TEAD1 share in particular shows nothing

* **Labels aren't independent programs.** YAP/TAZ/TEAD co-occupy enhancers with **AP-1** at composite elements and act synergistically
  ([Zanconato et al. 2015, doi:10.1038/ncb3216](https://doi.org/10.1038/ncb3216)). Step 4 found a TEAD1 → TWIST1/2, PRRX1, TCF4 → E-box cascade and
  sub-threshold TEAD1 at "non-TEAD1" elements. Many "non-TEAD1" inputs belong to the same program, which dilutes any composition contrast.
* **Little contrast to work with:** the median TEAD1 share of input is 0.81, and peak calling dichotomises a continuous signal.
* **A global decline makes composition irrelevant anyway** (section 1).

## 4. Why loops and per-element changes look weaker than expected

* **Contact ≠ function.** In living cells, Sox2 transcription bursts are not associated with enhancer proximity ([Alexander et al. 2019, doi:10.7554/eLife.41769](https://doi.org/10.7554/eLife.41769)).
  Loop presence can persist (cohesin/CTCF) while output drops, and contacts can be a consequence of transcription rather than its cause.
* **What HiChIP measures:** H3K27ac HiChIP mixes acetylation and contact. Pooled maps with no replicates make per-link Δcontact noisy, and noise biases effects toward zero.
* **Loop calling:** "retained vs lost" is a thresholded call on noisy data. The continuous Δcontact is the better variable, and it does predict ΔRNA.

## 5. Tests (cheap ones first; none run yet)

| # | Test | Prediction if section 1 / H-a is right | Data |
|---|---|---|---|
| 1 | Penalty × promoter class (CpG o/e, housekeeping list, GABPA/YY1 motifs) | Penalty weaker at CpG/housekeeping promoters | on hand |
| 2 | Add identity/pathway covariates (ECM/fibroblast GO, tissue-specificity τ from GTEx, YAP targets) | If H-c, the penalty shrinks a lot | public gene sets |
| 3 | Penalty in induced vs repressed genes, and in IRF/STAT targets | Induced genes spared (already seen) | on hand |
| 4 | **Viral–host contacts from Rosencrance & Walsh Hi-C**: are large-input genes nearer to viral genomes? | Larger input → more viral contact → larger drop | public (check accession) |
| 5 | scRNA dose–response (GSE165291) | Penalty grows with viral load, convex in input size | public |
| 6 | Mediator/BRD4/Pol II ChIP or CUT&RUN in infected fibroblasts, if public | Coactivator loss at distal elements > promoters | literature search |

Tests 1–3 need no new data. Test 4 is where polymer models could actually be used, since that dataset has unbiased Hi-C with viral contacts.
