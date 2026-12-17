# Step 1. The starting distal regulatory landscape, uninfected HS68 at 48 h

Done on 25 September 2026. Scripts are `scripts/13_regulatory_landscape.py`, `scripts/14_landscape_figures.py` and
the Slurm job `scripts/13_landscape.sbatch`. It took about 1.5 minutes on 4 CPU with 24 GB.

## What was done

For genes we used GENCODE v19 on hg19. A gene counts as expressed in control if its mean salmon TPM over the two UI
replicates is at least 0.5, this gives 9 031 genes. The first run used TPM ≥ 1 and gave 6 731 genes, we replaced
it as too strict.

For elements we merged the UI ATAC peaks from the conservative overlap set, like `bedtools merge` does, removed the
ENCODE hg19 v2 blacklist, chrM and chrY. Then we removed every element within 2.5 kb of any transcript TSS. Promoters
were analysed by Ira, here they are used only as an exclusion border and as loop anchors.

Each element was annotated by overlap with UI peaks of H3K27ac, which makes it an active element, TEAD1 and CTCF,
and by the mean bigWig signal of ATAC, H3K27ac in ±1 kb, TEAD1 and CTCF. Activity is √(ATAC × H3K27ac), like in
the ABC model.

The main way to link elements to genes are UI H3K27ac HiChIP loops from FitHiChIP with 10 kb bins, q < 0.01 and
cis only. One anchor has the gene TSS and the other one an active distal element, and contact is the number of
pairs, cc. As a robustness check we also took all active distal elements within 100 kb of the TSS with a power law
contact of 5 kb divided by distance. The ABC like weight is activity times contact, normalised inside the gene as
`abc_fraction`. On the gene level we count active distal elements with and without TEAD1, their total activity and
the share of ABC weight coming from TEAD1 elements.

## Results

| Measure | Value |
|---|---|
| Merged UI ATAC peaks, then without blacklist, then distal | 173 521 → 171 540 → 124 043 |
| Active distal elements with H3K27ac | 44 012 |
| of them with a TEAD1 peak | 25 350, 57.6 % |
| UI HiChIP loops, q < 0.01, cis | 143 736 of 143 882 |
| Element to gene HiChIP links for expressed genes | 36 514 |
| Active distal elements linked by a loop to at least one gene | 20 867, 47 % of active ones, 60.6 % of them with TEAD1 |
| Median link distance and share of links longer than 100 kb | 219 kb and 73 % |
| Genes with at least one linked active distal element, median 4 elements | 6 995 of 9 031 |
| of them linked to at least one TEAD1 element | 6 264, 90 %; only to elements without TEAD1 731 |
| TEAD1 genes that have at least one active element without TEAD1 | 73.4 % |
| Median share of ABC input from TEAD1 elements | 0.81 |
| TEAD1 genes with TEAD1 share ≥ 0.95 and < 0.5 | 1 922 and 944 |
| Overlap of TEAD1 gene sets from HiChIP and the 100 kb window, Jaccard | 0.68 |

![Step 1 overview](results/step1_landscape_overview.jpg)

## What it means

The result of this step is the landscape after the last filter, the HiChIP loops. It has 20 867 active distal
elements connected by 36 514 links to 6 995 expressed genes, with a median of 4 elements per gene. Everything below
is about this final set.

The landscape of TEAD1 genes is not uniform, and this is exactly the contrast the hypothesis needs. By HiChIP 6 264
genes get input from at least one element with a TEAD1 ChIP peak, and 73 % of them also have active elements without
TEAD1. The TEAD1 share of the ABC weighted input, loop strength times activity, is spread widely with a median of
0.81. For 1 922 genes the input is almost all from TEAD1, at least 0.95, and for 944 genes it is less than half,
see panel D. So we can compare genes with only TEAD1 input and genes with TEAD1 plus alternative elements at the
same TEAD1 loss.

A binary label TEAD1 gene is useless for selection. The reason is an early filter, the TEAD1 ChIP peak overlaps 58 %
of all active distal elements and 61 % of those linked by loops. Because of that 90 % of genes with a distal
landscape have at least one TEAD1 element after HiChIP, and only 731 genes have elements without TEAD1 only. The
label also grows with the number of elements of a gene, panel B. So regulated by TEAD1 has to be defined
quantitatively by the TEAD1 share of the input `abc_TEAD1_share_HiChIP` and by the TEAD1 loss during infection in
step 2, corrected for landscape size `n_distal_HiChIP`.

HiChIP does not just refine the landscape, it changes what is in it. Only 47 % of active distal elements are linked
by loops. The median link distance is 219 kb and 73 % of links are longer than 100 kb, panel C, so a linear window
misses most of the real input. A ±100 kb window gives a similar number of links but a different set of TEAD1
genes, Jaccard 0.68. Distances for elements with and without TEAD1 are the same, so the element type is not mixed
up with link distance.

## Limitations

We lowered the expression threshold to TPM ≥ 0.5. With TPM ≥ 1 only 6.7 thousand genes were left because the TPM
distribution is squeezed by very highly expressed fibroblast genes. The conclusions did not change with the
threshold, the 90 %, 73 %, 0.81 and Jaccard 0.68 stay practically the same. The element table does not depend on
it at all. HiChIP resolution is 10 kb, so all active elements in an anchor bin get the contact of that bin, and
H3K27ac HiChIP mostly sees loops between acetylated regions. Alternative TSSs within 2.5 kb exclude an element as a
promoter. Motifs were not annotated here, and promoter features were not computed, they are joined from Ira's
results by `gene_id`.

## Files

| File | One row is | Key columns |
|---|---|---|
| `distal_elements_UI.tsv.gz` | distal ATAC element, 124 043 | coordinates, `dist_nearest_TSS`, `H3K27ac_peak` and `active`, `TEAD1_peak`, `CTCF_peak`, signals, `activity`, `element_id` |
| `element_gene_links.tsv.gz` | element to gene link for expressed genes | `link` that is HiChIP or window100kb, `cc`, `distance`, `contact`, `abc_score`, `abc_fraction`, `TEAD1_peak`, `TEAD1_signal` |
| `gene_landscape.tsv.gz` | expressed gene, 9 031 | `TPM_UI`, `TPM_HCMV`, `n_distal_*`, `n_TEAD1_*`, `n_nonTEAD1_*`, `act_TEAD1_*`, `act_nonTEAD1_*`, `abc_TEAD1_share_*`, `TEAD1_distal_gene`; suffix `_HiChIP` is the main version and `_win` the robustness check |
| `step1_stats.json` | | all numbers from the table above |
