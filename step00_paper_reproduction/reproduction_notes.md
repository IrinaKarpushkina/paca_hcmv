# Methods, agreements and limitations

Original paper: [Sayeed, Parameswaran et al., eLife, version 3](https://elifesciences.org/articles/101578), DOI [10.7554/eLife.101578.3](https://doi.org/10.7554/eLife.101578.3). Data: [GSE254741](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254741), subseries GSE254734–GSE254737. The authors' supplementary tables were obtained from the eLife website. Transcript annotation: [GENCODE v19](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz).

## What exactly was reproduced

This is a reproduction of the main **computational panels from the processed data**, not an independent repeat of the whole statistical analysis. Gene TPMs and signal matrices were recomputed. For differential expression, differential peaks, motifs, pathway enrichment and GWAS enrichment we used the DESeq2, DiffBind, HOMER, Enrichr and RELI results published by the authors. Their p-values were not re-estimated. A new installation of R, DESeq2 and DiffBind is not needed for any of this and was not made. We found no figure-drawing code from the authors in the material we examined; the scripts used here are our own and are openly available.

Raw FASTQ/SRA, BAM files and `allValidPairs` lists were not downloaded. Work on NHDF, TT-seq and single-cell data had not started at this stage.

| Panel | Source and action | Fidelity of the reproduction |
|---|---|---|
| 2A/B | Counting the rows of the three ATAC-seq categories in GEO | All six numbers matched; circle sizes were chosen proportional to the categories |
| 2C/D | Eight BigWig files of the individual replicates; all 226831 HS68 regions and 187472 ARPE-19 regions | Signal recomputed, ±1 kb window, 20 bp step; row order and styling may differ |
| 3A/B | 7704 motif models from supplementary file 2 | The authors' statistics; family colours assigned by rules stated explicitly in the script |
| 3C/D | Percentages of sequences with motifs, from the same file | The paper does not name the representative motifs. An explicit selection rule was used, so these bars are not an exact numerical copy of the figure |
| 4A | Ten pooled BigWig files: ATAC, HiChIP, TEAD1, CTCF, H3K27ac | All HS68 regions, ±5 kb window, 100 bp step; identical row order across modalities |
| 4B | Pooled BigWig files, ready-made FitHiChIP loops, GENCODE v19 | Tracks for the same loci redrawn; genomic windows, transcript models, smoothing and arc appearance are all set explicitly |
| 5A | Ready-made DESeq2 table from GEO, human ENSG entries selected | 1155 up-regulated and 1197 down-regulated genes matched |
| 5B | The authors' Enrichr results, KEGG_2021_Human | All pathways with adjusted P < 0.05 are shown, separately for up- and down-regulated genes. The original figure shows a narrower list |
| 5C | The 41 genes of the original figure; TPM from Salmon | Directions of change recovered; rows of linear TPM were converted to Z-scores. The exact source matrix of the figure has not been published |
| 5D | Four quant.sf files, exact matching to GENCODE v19 transcripts, TPM summed per gene | An independent repeat of the TPM calculation. The mean, the sample standard deviation and both replicates are shown explicitly |
| 6E | Supplementary file 14, RELI | Enrichment values recovered; the disagreement with the significance stated in the paper's caption is kept rather than removed by selecting data |
| Additional quality control | RNA PCA and correlations, plus the published ATAC metrics | PCA on the 2000 most variable genes after log2(TPM+1); this is a separate control, not a copy of the DESeq2 VST |

Figure 1 and panel 6D are conceptual schematics rather than computational results and were not redrawn. Panels 5E and 6A–C are western blots and a gel. They cannot be reproduced from GEO; the downloaded original figures are kept only in `metadata/reference_figures` for comparison and are **not counted as replication results**. AltAnalyze/Sashimi alternative splicing was not recomputed, because that needs junction matrices or alignments.

## Key details of the authors' methods

- Main HS68 experiments: 48 hours after infection with TB40/E, MOI 5; ARPE-19 ATAC-seq: MOI 10. RNA/ATAC/ChIP have two biological replicates each; HiChIP has three.
- Genome assembly hg19. For RNA-seq the HCMV TB40-BAC4 sequence, EF999921.1, was added.
- The authors' upstream RNA processing: nf-core/rnaseq 3.8.1, STAR 2.7.10a, Salmon 1.5.2, DESeq2 1.30.1. Here the starting point is the ready-made quant.sf files and the DESeq2 table.
- Supplementary file 11 states `DESeq(betaPrior=TRUE)` and `results(alpha=0.01, lfcThreshold=1, altHypothesis="greaterAbs")`. This tests the effect against a two-fold change, rather than testing the null of no effect and then filtering.
- The authors' peaks: conservative ENCODE intersection of replicates, MACS2, DiffBind 3.6.5 / R 4.2.1, FDR < 0.01 and at least a two-fold change. Rerunning DiffBind on normalized BigWig files is not equivalent to working from the read count matrix, so the authors' result is used here.
- Motifs: a modified HOMER and CisBP 2.0. Pathways: Enrichr; KEGG 2021 was kept for comparability instead of a current, updated database.
- The GEO metadata describe BigWig normalization with deepTools `bamCoverage --normalizeUsing BPM --binSize 10`. Already normalized signals were not normalized again.
- The coordinates in the DiffBind tables are inclusive and 1-based: verified with `width = end - start + 1`. The centre is converted to 0-based coordinates before the BigWig signal is extracted.
- Every region enters the calculations. To display hundreds of thousands of rows in an image, neighbouring sorted rows are averaged; regions are never randomly subsampled. Missing BigWig signal is treated as zero, which is stated explicitly in the code.

## Discrepancies found

1. **Hippo: 42 instead of 41.** Supplementary file 13 contains 22 down-regulated and 20 up-regulated significant genes. The original figure shows 41 genes: CTGF is missing. Panel 5C keeps the composition of the original figure, and the extra significant gene is recorded in `tables/Hippo_paper_discrepancy.tsv`. It must not be silently dropped from the later analysis.
2. **GWAS: not every group supports the significance that is claimed.** In the table, the adjusted P values for optic cup area are 0.023 (Eastern Asian), 0.94 (European) and 0.0021 (Southern Asian). The European group is not significant even at a threshold of 0.05. For lobe attachment the P values are 0.0069, 0.012 and 0.036. In our plot, values ≥0.01 are marked in purple; that is the threshold given in the description of how phenotypes were selected in the table. It does not reproduce the colouring of the original caption.
3. **Motifs 3C/D.** For TEAD we selected the most significant motif in the closed regions, and for CTCF the most significant motif in the unchanged regions; the exact identifiers and percentages are in `tables/figure3_selected_motifs.tsv`. We do not know which representative the authors chose, so we do not claim that these bars match to the last digit.
4. **Pathways 5B.** The processed table from the authors contains significant pathways that are absent from the figure, for example Calcium signaling and MAPK signaling. We kept them in our full visualization rather than deleting them for the sake of a closer visual match.
5. **Zero P values.** The published RNA table contains P=0 values caused by numerical rounding or loss of precision. In the plot they are drawn at −log10(P)=320 and labelled accordingly; no new p-values were invented.
6. **TPM and the DESeq2 fold change are different quantities.** The drop in the mean TEAD1 TPM need not equal the published DESeq2 fold change, because the normalizations differ. Both quantities are reported separately.
7. **The numbers reported for TEAD1.** The GEO table gives log2FC = −1.857398, a 3.623536-fold decrease, and adjusted P = 1.932665 × 10⁻²⁵. The text of the paper reports a 3.7-fold decrease and P = 1.9 × 10⁻²⁹. The direction of the effect agrees, but these numbers are not identical; in this reproduction the published table takes precedence. The values are recorded in `metadata/final_audit.json`.

## Provenance and integrity

`metadata/download_manifest_verified.json` and `metadata/extra_manifest.json` hold the URL, size and SHA-256 of every downloaded file. This checks the integrity of our own copies; it is not a comparison against an independent checksum from the authors. `metadata/python-packages.txt` records the installed versions. `metadata/outputs_sha256.txt` holds the checksums of the results produced on the cluster.

Two of the eLife supplementary files (5 and 7) failed to download because of timeouts. For the main computational panels their absence is covered by the ready-made loops, peaks and signals in GEO; all other tables were obtained successfully. No missing table was ever replaced with synthetic values.

Every JPEG was inspected after it was drawn; overlapping scale labels and a clipped edge of the RASSF2 locus were fixed. The numerical results and the limitations matter more than pixel-level similarity to the published figures.
