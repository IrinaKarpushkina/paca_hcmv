# Hi-C from Rosencrance & Walsh 2025 and polymer modelling: what exists and what I propose

*4 November 2026. Only reading the paper and looking up the accession. Nothing was downloaded and nothing was run.*

Source: Rosencrance et al., *Nat Commun* 2025, "Microtubule mechanotransduction refines cytomegalovirus interactions with and remodeling of host chromatin", [doi:10.1038/s41467-025-62921-5](https://doi.org/10.1038/s41467-025-62921-5) (full text taken from PubMed Central, PMC12350610).

## 1. The Hi-C data: what has been checked

| Parameter | Value | Source |
|---|---|---|
| Accession | **GSE284783** (Hi-C), BioProject PRJNA1200657. Neighbouring series: GSE284780/81 (RNA, TT-seq; we already use these), GSE284782 (CUT&RUN) | OmicsDI ([GSE284783](https://www.omicsdi.org/dataset/geo/GSE284783), [PRJNA1200657](https://www.omicsdi.org/dataset/project/PRJNA1200657)) |
| Cells | NHDF (primary neonatal foreskin fibroblasts, Lonza CC-2509), the same ones as in our NHDF TT-seq | Methods |
| Virus | TB40/E (UL99-mCherry), MOI 5, as in HS68 | Methods |
| Protocol | Arima Hi-C+, ordinary (not enriched) Hi-C | Methods |
| Time points, series 1 | infection at 72, 96 and 120 h, 2 biological replicates each; mock in 2 replicates at 72 and 120 h (4 mock in total) | Results |
| Time points, series 2 | siControl / siSUN1 / siATAT1, infected and mock, at 72 h (2 samples per condition) and 96 h (a second pair of replicates). This is the same design as our NHDF TT-seq | Results, Methods |
| Assembly | **hg38** plus the TB40/E genome (concatenated reference). Our HS68 is in hg19 and needs liftOver | Methods |
| Processing | nf-core/hic (HiC-Pro), matrices at several resolutions, .hic via hicpro2juicer. Compartments with dcHiC at 100 kb, TADs (insulation, diffDomain) at 10 kb, virus–host trans contacts at 250 kb | Methods |
| Depth | Not stated in the text. The authors pooled replicates "for depth", which means a single replicate is probably shallow and loops at 5 kb are unlikely to be reliable | indirect |

**Not checked:** which processed files are on GEO (.hic, .cool, bigWig of viral contacts) and how large they are. GEO and ENA are blocked from my environment (403 and reCAPTCHA). This takes a minute to check in a browser, or from your machine.

### What the authors have already found (the parts that matter for us)

* After infection there are fewer interchromosomal contacts and fewer contacts between arms, and more contacts within arms.
* Compartments weaken: more A–B contacts, fewer A–A and B–B. There are few A↔B flips; what mainly changes is the strength.
* TAD insulation drops, more so in A compartments. 1799 TADs are significantly rearranged, most of them in A1/A2.
* Closing TEAD1 and CTCF peaks (our HS68 data!) are enriched in A compartments. Repressed genes sit in A2 with rearranged TADs.
* Viral genomes contact the host mainly in A, especially A2/A3. The top 10% of 100 kb bins are called VER (virus-enriched regions).
* Transcription is weakly related to compartment flips and moderately related to compartment strength.

## 2. How this relates to our results

Our result: infection lowers the output of distal enhancers globally and multiplicatively; genes with a large distal input (many private enhancers, a large summed HiChIP contact) fall more, and the penalty is convex; the TEAD1 composition does not matter.

Their picture (weaker A compartments and weaker TAD insulation inside active chromatin) offers a physical candidate for this global axis. If enhancer–promoter connectivity drops because of architecture, the genes that depend on many long-range contacts should suffer most. But the connection is not proven: we do not know where our "big" genes sit on their maps, nor whether it is contact probability that changes for those genes.

## 3. The question modelling could answer

**Can a single global physical change (lower cohesin processivity or density, weaker A–A attraction, host chromatin displaced by viral compartments) reproduce both the Hi-C changes after infection and our convex penalty for genes with a large distal input?**

If it can, then "alternative landscape = liability" gains a mechanistic basis: depending on many long-range contacts makes a gene vulnerable to a global drop in connectivity. If no such parameter produces a convex penalty, then the axis is not architectural but biochemical (the pool of coactivators, Pol II), and that is a result in itself.

## 4. Proposed plan, step by step

**Step 0. A direct test without simulations (test 4 from `biological_interpretation.md`).** Cheap, and it needs only the processed matrices at 100 kb and 10 kb, not the fastq files.

1. For every gene in our model (liftOver hg19 → hg38): the compartment and its ΔE1, Δinsulation around the TSS, and whether the gene falls in a VER or has viral trans contact.
2. Test whether the penalty grows with viral contact and with compartment weakening after adjusting for the size of the distal input. Do these features explain part of the "input size effect"?
3. Add these features to the step 11 benchmark. This is the first genuinely new feature we have been missing.

**Step 1. Polymer model: loop extrusion plus a block copolymer (A/B), polychrom/OpenMM.** On 3 to 5 regions of 5 to 10 Mb containing genes with large and small input (for example FRMD6, RASSF2 and controls).

* Fit to the mock NHDF Hi-C (CTCF barriers from CTCF ChIP in HS68 or from CUT&RUN, A/B from E1).
* Vary one parameter at a time: cohesin processivity or density, the strength of A–A, a "sticky" viral body that binds A chromatin. Keep whichever best reproduces the infected Hi-C (P(s), insulation, saddle).
* Compute enhancer–promoter contact probabilities from the ensemble and check whether the best parameter gives a larger and convex drop for genes with a large input.

**Why not other models:** HiP-HoP needs ATAC/H3K27ac in the same cells (ours are HS68 while the Hi-C is NHDF), and MiChroM and PRISMR on the whole genome are too heavy for a course project and add little to the question. Loops at the 5 kb level are probably not resolved in this Hi-C, so we model at 10–25 kb.

## 5. Limitations we should state honestly

* Different cells (HS68 and NHDF) and different times (48 h and 72–96 h). Our HS68 → NHDF transfer already works (ρ ≈ 0.4), which partly settles the question.
* hg19 ↔ hg38 liftOver.
* Hi-C gives a population average. Host contacts account for about 15% of the viral reads, so there may be few of them per gene.
* Depth is unknown until we look at GEO.

## 6. What I need from Ira

1. Agreement on the order: step 0 first, then step 1.
2. A list of the processed files in [GEO GSE284783](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284783) with their sizes (or permission to look from your machine). I will not download anything heavy without your go-ahead.
