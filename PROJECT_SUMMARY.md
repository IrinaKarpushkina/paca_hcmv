# Project summary: HCMV, TEAD1 and the distal regulatory landscape

This file is the quick way into the project. Details are in the README of each step, and the full story is told
in `docs/SYNTHESIS.md`. Course CBIO7102 at MBZUAI, authors Irina Karpushkina and Vadim Gvozdev.

## 1. Question and data

The paper we started from is Sayeed et al., eLife 2024. It says that HCMV breaks TEAD1 binding in infected
fibroblasts, and after that accessibility, H3K27ac, loops and expression of TEAD1 and YAP targets go down.

Our hypothesis H1 was buffering. At the same TEAD1 loss, genes that have many active distal elements without
TEAD1 should fall less, because this alternative landscape works as a reserve.

The main dataset is HS68 at 48 h from GSE254741 with RNA-seq, ATAC, ChIP for TEAD1 and H3K27ac and H3K27ac HiChIP,
all on hg19. Everything about chromatin and loops was measured only here. As an independent check on RNA level we
used NHDF at 72 and 96 h from GSE284780 and GSE284781, by Rosencrance and Walsh in Nat Commun 2025. These are
paired TT-seq, that is RNA labelled for 1 hour, and total RNA, siControl, 12 pairs. There is no chromatin data for
NHDF. Later we added single cell RNA of HFF from GSE165291, PRO-seq from GSE113394 and NHDF Hi-C from GSE284783.

## 2. Models

The main model of step 2 that tested H1 is OLS with HC3 errors on 6 264 genes that have at least one TEAD1 element
linked by a HiChIP loop:

ΔRNA ~ ΔTEAD1_prom + TEAD1_prom + ΔTEAD1_dist + log(1+A_TEAD1) + log(1+A_nonTEAD1) + I(A_nonTEAD1>0) + **ΔTEAD1_dist × log(1+A_nonTEAD1)** + ΔA_nonTEAD1 + log2TPM_UI + ATAC_prom + H3K27ac_prom

Here ΔRNA is log2FC HCMV vs UI from the authors DESeq2, ΔTEAD1_dist is the ABC weighted TEAD1 LFC over the
linked TEAD1 elements, A_TEAD1 and A_nonTEAD1 are sums of ABC weights, that is activity times contact, of linked
elements with and without TEAD1, and ΔA_nonTEAD1 is the change of their activity ½(ΔATAC+ΔH3K27ac). Buffering
means the interaction term is negative. We got +0.043 with p = 0.004.

The final model of step 7 that describes the mechanism uses 6 426 genes with at least one distal link:

ΔRNA ~ **log(1 + n distal elements)** + ΔTEAD1_dist + ΔTEAD1_prom + log2TPM_UI + promoter CpG o/e + log gene length + ATAC_prom + H3K27ac_prom + gene class

## 3. Results

| # | Result | Key numbers | Where |
|---|---|---|---|
| 1 | Paper reproduced | 12 computational panels, 20 of 20 control counts match | step 0 |
| 2 | Landscape | 44 012 active distal elements, ATAC ∩ H3K27ac further than 2.5 kb from a TSS, 36 514 HiChIP links, 6 264 genes with TEAD1 input | step 1 |
| 3 | **H1 rejected, the sign is opposite** | interaction +0.043, p = 0.004; in the small TEAD1 tercile genes with a big alternative landscape fall by −0.27 [−0.41; −0.14] more | step 2 |
| 4 | Infection response reproduces in NHDF | ρ with HS68 0.70–0.77 for total and 0.54–0.57 for TT; 90–98 % of HS68 DEGs have the same sign; YAP NES ≈ −2.4 in all 5 sets | step 3 |
| 5 | H1 effect transfers to NHDF | total −0.16 at 72 h and −0.24 at 96 h, already visible in TT-seq | step 3 |
| 6 | Why elements without TEAD1 go down | GC is the main covariate, ρ = 0.60; local spreading of TEAD1 loss, slope 0.22 within 5 kb and HiChIP hub β = 0.13; a cascade TEAD1 → TWIST1/2, PRRX1, TCF4 → E-box enhancers; AP-1 elements are stable; the E-box input does not carry over to expression | steps 4–5 |
| 7 | What does NOT explain H1 | promoter, gene architecture, loops; the penalty for a big landscape is the same with and without TEAD1 | step 6 |
| 8 | **Mechanism: the size of the distal input matters, not its composition** | log(1+n) −0.225 [−0.268; −0.183], that is −0.035 log2 per element; TEAD1 share of the input +0.028, n.s.; TEAD1 and non TEAD1 input −0.060 and −0.047; contact deciles from +0.08 to −0.90, extremes −0.98; induction is not suppressed, β ≈ 0 for induced genes; NHDF TT 72 h −0.193 | step 7 |
| 9 | The drop is distal, not global | stable differential distal minus other promoters for H3K27ac **−0.77 [−0.81; −0.73]** and ATAC **−1.02 [−1.05; −0.99]**; at equal mock strength the gap is −0.9 to −1.0. Absolute values per class are **not identifiable** and do not replicate between replicates; the normalisation constant does not change slopes | step 8 stage 2a, step 16 A1–A2b |
| 10 | The flip explained | elements of `manyAlt` genes look more intact only because of GC and CpG, +0.22 becomes +0.01 after correction; the gene falls more because of the number of elements, group effect −0.15 becomes −0.03. The idea that the mark stays but contact weakens is rejected, these genes lose less contact | step 9 |
| 11 | Contact is a second independent axis, observational | Δcontact per link → ΔRNA +0.30 per log2 after removing anchor H3K27ac; landscape size next to it −0.22; causality not shown | step 9 |
| 12 | Not an artefact of linearity or of element calling | flexible models like GBM and deep sets give the same; models on raw tracks learn the same penalty without any peak calling | steps 13, 14 |
| 13 | Single cell check | 5 of 6 preregistered predictions confirmed; the penalty appears together with the virus and saturates | step 15 |
| 14 | Coactivator competition, the idea that strong elements are protected is rejected | sign is opposite; distal elements lose 0.9–1.0 log2 more than promoters at equal mock strength; k depends on the specification, 0.21–0.58 | step 16 |
| 15 | **The penalty switches on before viral DNA replication** | at equal load the penalty is already full in IE dominated cells, −0.146 vs −0.084 | step 18 |
| 16 | **Next to the viral genome the penalty almost disappears** | −0.11 vs −0.49; interaction +0.10 to +0.20 on five responses; survives compartment, pseudo virus and expression controls. Elements near the virus keep H3K27ac, +0.13 and +0.10, while promoters in the same bins lose more, −0.051. Pieces of the viral genome are indistinguishable, 0.99 of the noise ceiling | step 19 |
| 17 | **Resistance is written in the promoter** | binding of GABPA +0.281, NRF1 +0.207, YY1 +0.223; dose response −0.304 → −0.146 → −0.087; not GC, interaction with GC −0.004 | step 21 |
| 18 | No second TEAD1, but CTCF stands out the other way | of 15 factors with fibroblast ChIP only CTCF is robust, +0.153 in HS68 and +0.120 in NHDF. YAP1 is a subset of TEAD1 elements, not a new axis | step 22 |
| 19 | Penalty in bystander cells is not interferon | difference between ISG thirds −0.002 [−0.036; +0.033], although interferon does change the overall response, −0.083 vs −0.045 | step 20 |
| 20 | Programs across cell states | median number of elements of a program against its response ρ = −0.52; fibroblast identity and the penalty diverge; no stemness | step 23 |
| 21 | **Main result is not a processing artefact** | our own unshrunk DESeq2 gives −0.210 [−0.256; −0.164] vs −0.224 shrunk, ρ = 0.983; matching at equal activity −0.161, −0.252, −0.214; permutation null z = +7.6; four Hi-C libraries +0.182, +0.176, +0.121, +0.149 | step 24 A1, A2, D2, D3 |
| 22 | **The carrier of the effect are units, not peaks** | after stitching closer than 12.5 kb units keep −0.209 while single elements go to −0.055 | step 24 A3 |
| 23 | **The penalty sits on polymerase release and is there already at 4 h** | PRO-seq body −0.172, pause −0.092, pausing index +0.080; technical null −0.018, n.s.; the same at 4 h | step 24 B2 |
| 24 | **The virus does not switch far elements off, it disconnects them** | contact +0.216, +0.183, +0.085, −0.154 by distance, the sign flips at 127 kb with a median of 218 kb; polymerase on elements is up at every distance | step 24 B1 |
| 25 | Viral proteins as alternative TFs, not supported | IE2 does not go where TEAD1 left, the sign is opposite and zero in DFF-ChIP; the apparent rescue is reproduced by a sham Pol II track, +0.536 vs +0.363 | step 24 B3 |
| 26 | Replication timing does not explain step 19 | correlation with viral contact +0.746, but the interaction does not drop, it grows from +0.189 to +0.215 | step 24 C1 |

## 4. Final answer

**There is no buffering.** Infection lowers the productivity of distal regulation in general and not only the
TEAD1 arm. How vulnerable a gene is depends on the **number of enhancers it relies on**, not on which factor sits
on them. The alternative landscape is not a reserve, it is a liability. The mechanism from the paper, the loss of
TEAD1, is right and reproduces, but it is one of two axes. The second one is a general tax on every distal input,
and it is there even for genes with no TEAD1 at all, −0.075 with p = 0.034.

## 5. Not done or still open

| What | Status | Why it is not critical |
|---|---|---|
| Step 8 stage 1, fraction of viral reads in ATAC and H3K27ac | the alignment job on the cluster was running very slowly when we wrote this, its result is not used | stage 2a already showed that the drop is distal, and the relative conclusions do not depend on normalisation |
| Physical reason why enhancers lose productivity | partly measured in step 24 B2 | PRO-seq showed the penalty is on polymerase release and is there at 4 h, so the explanation must be immediate; but coactivator competition itself is not proven, this would need p300 or BRD4 ChIP or H3K27ac with spike-in |
| Direction of contact and transcription link | not established | needs a perturbation experiment |
| TWIST1 and TCF4 binding by ChIP | not done | ChIP-Atlas has no such experiments in fibroblasts, so the cascade is inferred from correlation |
| HiChIP replicates, 3 plus 3 | not used | contact was taken from the pooled `.hic`; all **Hi-C** replicates are used now, step 24 D3 |
| Sign of the TT minus total difference | **closed** in step 24 D4 | there was no contradiction, the group contrast was written as small minus big landscape and the slope per increment. Difference of slopes with paired bootstrap −0.053 [−0.077; −0.028] |
| Report prediction that Pol II falls on promoters near the virus | **tested and failed** | promoters near the virus gain polymerase, +0.051 pause and +0.108 body |

## 6. Limitations

Chromatin and loops were measured only in HS68, so the transfer to NHDF is an association with external
features. Element changes are the authors DiffBind LFC, there are no ChIP replicates in GEO, and the GC dependence
may be partly technical. HiChIP is built on H3K27ac, so contact partly repeats acetylation. NHDF at 72 h has only
two library pairs. And TT minus total is a difference of relative responses of two fractions, it is not RNA
stability and not an absolute synthesis rate.
