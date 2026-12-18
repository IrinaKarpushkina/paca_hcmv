# Audit of external data for HCMV_research_proposal_14_weeks

Date of check: 17 September 2026. We checked the proposal as submitted, the Rosencrance & Walsh paper, GEO/SOFT records, the GEO file lists, the ENA run metadata and example gene-count files. The original proposal was not modified. Neither differential expression nor the project hypothesis was tested.

## Verdict

The extension is appropriate and practically feasible. The independent RNA-seq data make it possible to assess how consistent the transcriptional response is, and the paired TT-seq/total RNA data make it possible to study the divergence between the two RNA fractions. There is no full independent replication of the TEAD1 hypothesis: NHDF have no TEAD1 ChIP, ATAC or H3K27ac data of their own from which the alternative element set could be rebuilt. The chromatin features from HS68 therefore remain external and are not re-measured.

## 1. Three different meanings of independent verification

1. Independent outcome: the NHDF RNA fold change is compared with the HS68 RNA fold change — acceptable.
2. Transferability of a feature: features fixed in advance in HS68 are compared against NHDF RNA/TT-seq — acceptable as an association in a different model.
3. Replication of the main hypothesis: re-measuring TEAD1 loss, the alternative elements and the RNA in NHDF — impossible with the data listed here.

A positive result for point 2 does not establish point 3. A negative result is also ambiguous, because the starting landscape and the time point differ.

## 2. What the external study contains

Rosencrance & Walsh, Nature Communications, 13 August 2025, DOI 10.1038/s41467-025-62921-5 [1].

NHDF are primary dermal fibroblasts; the HS68 cells of the original study are a different model. The external RNA/TT data come from the control siRNA arms and from additional intervention arms. For the proposal we keep siControl-A/B, mock and infected, at 72 and 96 hours.

The pairing is confirmed by the description of total RNA isolation before enrichment of the nascent fraction, and by the matchedTT sample names. The one-hour labelling window is already stated correctly in the proposal.

The external paper reuses the ATAC/TEAD1/H3K27ac/CTCF data of Sayeed et al.; these are not new chromatin measurements in NHDF.

The study's own CUT&RUN measures H3K4me3 and H3K9me3, not TEAD1 and not H3K27ac [4].

Conventional Hi-C can add TAD and compartment context, but it cannot substitute for the original measurements of activity and of TEAD1.

## 3. The verified RNA and TT design

GSE284780 and GSE284781 each contain 24 libraries. The main comparison needs 12 from each:

- 96 h: mock — A/Rep1, B/Rep1, A/Rep2, B/Rep2; infected — the same set. That is 8 biological samples, with 4 libraries of each type per condition.
- 72 h: mock — A/Rep1, B/Rep1; infected — A/Rep1, B/Rep1. That is 4 samples, with 2 libraries of each type per condition.
- In total, 12 biological-sample/fraction pairs = 24 sequenced libraries of two types. This is not 24 independent biological samples.
- The four libraries at 96 h have the structure 2 control reagents × 2 Rep. These are not four confirmed independent donors.
- Replication at 72 h is weaker: one Rep block and two control reagents.
- The full batch/donor provenance is not given in the metadata and should not be guessed.

Paired accessions:

| Time | Condition | siControl/Rep | TT | Total RNA |
|---|---|---|---|---|
|96|mock|A/1|GSM8693261|GSM8693285|
|96|mock|B/1|GSM8693262|GSM8693286|
|96|infected|A/1|GSM8693263|GSM8693287|
|96|infected|B/1|GSM8693264|GSM8693288|
|96|mock|A/2|GSM8693269|GSM8693293|
|96|mock|B/2|GSM8693270|GSM8693294|
|96|infected|A/2|GSM8693271|GSM8693295|
|96|infected|B/2|GSM8693272|GSM8693296|
|72|mock|A/1|GSM8693277|GSM8693301|
|72|mock|B/1|GSM8693278|GSM8693302|
|72|infected|A/1|GSM8693279|GSM8693303|
|72|infected|B/1|GSM8693280|GSM8693304|

The machine-readable form of this table - accessions, count-file URLs and file sizes - is
[`config/data_manifest.tsv`](../config/data_manifest.tsv), which `pixi run download` and `pixi run verify` read;
the per-library QC summary is in
[`step03_nhdf_external/results/step20_nhdf_qc/sample_sheet.tsv`](../step03_nhdf_external/results/step20_nhdf_qc/sample_sheet.tsv).

## 4. Formats and processing

We checked the two downloaded examples GSM8693261_TT01_gene_counts.txt.gz and GSM8693285_TR01_gene_counts.txt.gz: 61,703 rows each, three columns (versioned Ensembl ID, symbol, integer count). Both files are approximately 0.47 MB gzipped.

The external dataset provides HTSeq gene counts, so tximport is not needed for it. Read the tables and assemble the count matrix directly; keep tximport for the Salmon estimates of the original study, where it is appropriate.

Before the analysis, remove the technical summary rows, and check the human identifiers, duplicates and annotation provenance. Checking two example files does not replace validating all of them.

The assemblies differ: hg19 in the original study, hg38 in the external one. For gene-level comparison, use stable Ensembl IDs and check for ambiguities, rather than coordinate liftOver. Comparisons of genomic regions need a separate lift-over procedure and a report of the losses.

The GEO metadata and the paper's methods disagree about some software version numbers. GEO also reports duplicate removal. If exact reproduction is required, check the published code and logs; do not treat the methods text as a complete record of the pipeline.

BigWig files are normalized coverage and are not a substitute for counts in DESeq2. Auditing alignment or read-through requires BAM/FASTQ files, or ready-made results of the corresponding analysis.

## 5. Assessment of the four proposal questions

### Question 1 — feasible

Estimate the effects separately in HS68 at 48 h, NHDF at 72 h and NHDF at 96 h, then compare the effects together with their uncertainty, and compare the programmes.

For NHDF at 96 h, the starting count model is `~ Rep + siControl + infection`; the final specification should follow PCA/QC and a rank check. For 72 h, use `~ siControl + infection`, with very few residual degrees of freedom.

Do not pool the studies as extra replicates, and do not use batch correction to remove the differences in cell type or time point.

"Significant in one study, not significant in another" does not mean that the effects differ. Consider the difference between effects and its uncertainty. Do not compare a difference of shrinkage estimates against ordinary standard errors without a coherent statistical procedure.

Use the measurable human genes as the common background; run GSEA on ranked statistics, with matched gene sets and identifiers.

This is a check of consistency between models, not a strict replication of the same perturbation.

Define the TEAD1 groups before looking at the external response.

### Question 2 — remains entirely on HS68

The external data do not measure a comparable loss of TEAD1 in NHDF. The value L_HS68 cannot be declared to be L_NHDF.

For the main hypothesis it helps to add an explicit L × B interaction; a model with only the main effect of B tests the association conditional on L, but does not show that B weakens the dependence of RNA on L.

The number of alternative elements, the number of TEAD1-positive elements and the total number may be algebraically dependent. Fix the parameterization and check for collinearity.

When transferring to the external data, estimate B_HS68 → ΔRNA_NHDF; if L_HS68 is included, call it an external feature. Do not claim "buffering under a comparable loss of TEAD1 in NHDF".

### Question 3 — feasible with the right model

Define D_g = log2FC_TT,g − log2FC_total,g.

This is a difference between the relative responses of the fractions, not a difference between absolute concentrations.

Account for the pairing of the two fractions from the same biological sample and for the fixed A/B and Rep blocks. dream suits repeated measurements, but the number of biological samples is small, so do not add many random effects automatically. Check the robustness of a simple model or a paired contrast.

Handle normalization and the mean–variance relationship separately for each fraction; TT and total libraries differ in composition and depth. A single shared normalization step does not guarantee comparability.

The one-hour nascent fraction reflects synthesis plus the processing and survival of the molecules within that window. A divergence allows a post-transcriptional explanation, but it does not establish RNA stabilization, a half-life, or a direct transcription rate.

The TT/RNA methods do not confirm any external absolute RNA calibration. CUT&RUN spike-ins do not apply to RNA-seq. Conclusions about absolute molecules per cell should therefore not be drawn.

If the divergence is related to B_HS68, that is an external association. Total RNA holding steady while TT drops may also have a post-transcriptional cause; it is not direct evidence that alternative enhancers are at work.

Read-in and read-through must be taken into account, as must the mismatch between annotated expression and the productive transcript. If the available processed tables are sufficient, use them; otherwise this module will require additional data.

### Question 4 — only an additional descriptive check

GSM5029518 does contain an unperturbed time course of primary HFF, 10x 3′ v2, Merlin, conditions at two viral loads, a cell-level sparse matrix and time-point barcodes [5].

This is a different strain, a different model and a different library type. The label "unperturbed" does not mean that no procedures were applied: the metadata describe cell barcoding.

For host gene-set scores, use programmes fixed in advance, treat the conditions separately, and check sensitivity to depth and to the number of detected human genes. The viral fraction can be both a marker of cell state and a compositional factor; do not remove it automatically as "batch".

A single GSM covers several conditions, and thousands of cells do not provide thousands of biological replicates. Without independent samples, the assessment is descriptive.

3′ counts cannot reliably test TEAD1 exon 6, binding, or enhancer architecture.

The archive was inspected through its metadata and not unpacked; the exact number of cells passing QC and the number of independent replicates were not confirmed.

## 6. Hardware: verified volumes versus estimates

GB below are decimal (10^9 bytes) and MB are 10^6. The FASTQ sizes were computed from the ENA fastq_bytes field after matching SRX to GSM, for the siControl samples only; no FASTQ files were downloaded.

| Option | Verified download volume | Recommended starting resources — an estimate, not a benchmark |
|---|---|---|
|12 TT + 12 total gene-count files|5.767 + 5.687 = 11.454 MB gzip|4–8 CPU, 16 GB RAM; 5–10 GB of working disk for these analyses|
|Full processed archives of the external TT/RNA data, including the other conditions and tracks|530,667,520 + 265,820,160 bytes = 796.488 MB|16–32 GB RAM; 10–20 GB of working disk|
|scRNA GSM5029518 processed|193.7 MB as listed by GEO|8 CPU, 16–32 GB RAM with sparse matrices; 5–10 GB of disk|
|Recomputing the 12 total RNA FASTQ|35.360 GB gzip; roughly 9.7–41.1 million PE spots per library|8–16 CPU, 48–64 GB RAM per library aligned at a time|
|Recomputing the 12 TT FASTQ|106.988 GB gzip; roughly 34.4–69.9 million PE spots per library|8–16 CPU, 48–64 GB RAM per library aligned at a time|

Both raw datasets together: 142.347 GB of compressed FASTQ. A preliminary workspace budget for keeping all raw files, alignments and temporary files: 0.5–1 TB; refine it with a pilot run on a single TT library. Streaming or sequential processing lowers the peak disk usage. Run time depends on CPU, I/O and queueing; exact hours cannot be promised without a pilot.

STAR needs on the order of 30 GB RAM for a human index; the 48–64 GB is headroom for buffers and sorting, not a measured requirement of this project [8].

No GPU is required. Slurm is convenient for heavy reprocessing, but analysing count matrices does not require a cluster.

These estimates do not cover a full recomputation of the original HiChIP or the external Hi-C. Neither is needed for the minimal external RNA comparison. If raw Hi-C is included, it needs a separate audit of depth and files.

For the full project based on ready-made original peaks and contacts, it is reasonable to start with 32 GB RAM, 8 CPU and 50–100 GB of disk, and to limit parallel bootstrapping by memory.

## 7. What to change in the proposal

1. Rename the external block to "consistency of the transcriptional response and transferability of associations", not "independent replication of TEAD1 buffering".
2. Write out the exact A/B × Rep structure and the 12 pairs.
3. For the external data, replace tximport with direct import of HTSeq gene counts; do not change this for the original Salmon data.
4. In question 2, state the primary estimand explicitly, and the L × B interaction if what is being tested is a weakening of sensitivity.
5. In question 3, replace the promise to distinguish synthesis from accumulation with something more careful: "detect a divergence between the responses of the one-hour nascent RNA and total RNA, and assess its possible explanations".
6. Fix the HS68 groups before looking at the external results. If the external data are used to select features, they become part of development rather than an independent check.
7. Do not defer the feasibility of the main question to week 8: build a pilot architecture table in weeks 1–2. The main TEAD1 module is the principal risk, whereas the external RNA block is technically simpler.
8. Fourteen weeks are realistic given ready-made counts and contacts and a limited number of additional modules. Recomputing all raw data and the scRNA data at the same time should not be a commitment.
9. Interpret a negative external comparison as a lack of transferability under these conditions, not automatically as a refutation of the HS68 mechanism.

## 8. What has been checked and what is still needed

Checked: the composition of the GEO series, the control accessions, the pairing of the fractions by design and by sample name, the formats of two example count files, the sizes of all selected count files from the GEO indexes, the sizes of all selected FASTQ files from ENA, and the absence of new TEAD1/ATAC/H3K27ac measurements in the external dataset.

Not done: QC of all count matrices, donor/batch clarification beyond what GEO provides, statistical testing, inspection of the scRNA archive from the inside, a real benchmark of RAM and run time, and an audit of the raw Hi-C/HiChIP volume.

The remaining uncertainty does not block the minimal project, but these checks are needed before the models are finalized.

## Sources

[1] Rosencrance & Walsh, 2025: https://www.nature.com/articles/s41467-025-62921-5

[2] TT-seq GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284780

[3] Total RNA GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284781

[4] CUT&RUN: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284782

[5] scRNA sample: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5029518

[6] Hein & Weissman: https://www.nature.com/articles/s41587-021-01059-3

[7] dream documentation: https://new.bioconductor.org/packages/release/bioc/vignettes/variancePartition/inst/doc/dream.html

[8] STAR manual: https://github.com/alexdobin/STAR/blob/master/extras/doc-latex/STARmanual.tex

[9] TT file sizes: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284780/suppl/filelist.txt

[10] RNA file sizes: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284781/suppl/filelist.txt

[11] ENA TT study: https://www.ebi.ac.uk/ena/browser/view/PRJNA1200652

[12] ENA RNA study: https://www.ebi.ac.uk/ena/browser/view/PRJNA1200649
