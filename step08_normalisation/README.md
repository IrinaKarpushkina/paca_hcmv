# Step 8. Is the global drop a normalisation artefact

## Question

By 48 h viral DNA takes a visible part of the library. If the signal is normalised to the total read count, the host
signal sinks everywhere, and then the global H3K27ac drop with a median of about −1, which the mechanism of step 7
stands on, would be partly technical. So we wanted the fraction of viral reads in HS68 ATAC and H3K27ac ChIP, and the
same signal renormalised only to host reads.

A correction to the first plan, made on 19 October 2026. According to the GEO description the GSE254741 bigWigs were
aligned only to hg19 and normalised with BPM, `bamCoverage --normalizeUsing BPM --binSize 10`. Viral reads almost do
not map to hg19 and are not in the denominator, so dilution by the virus does not work directly, and a host only
normalisation would differ from BPM just by one constant per library. That is why the cluster job only counts read
fractions on a subsample, and the main check is where the signal goes when the BPM total is fixed, that is stage 2a.

## Stage 1 on the cluster

`scripts/28_viral_load.sbatch` builds a hybrid index of hg19 plus HCMV TB40/E-BAC4, EF999921.1, aligns the first 20
million spots of every run with bowtie2 `--local` and counts unaligned, viral, chrM and nuclear host reads at any MAPQ
and at q30 into `qc/viral_fraction.tsv`. SRR numbers were checked against NCBI SRA, ATAC is paired 2×151 and H3K27ac
single end, and GSM8056990 has two runs. It needs about 16 CPU, 64 GB and up to 16 hours, the index takes 1 to 1.5
hours and each run 15 to 40 minutes, and no BAM is kept. Run it from the repository root with
`sbatch step08_normalisation/scripts/28_viral_load.sbatch`. This job was very slow on our cluster and its result is
not used anywhere, stage 2a answered the question.

## Stage 2a locally from the GEO bigWigs

`scripts/28b_bpm_audit.py` computes the share of genome wide BPM signal per region class and log2 HCMV/UI over the top
half of regions of the class by UI signal. Results are in `results/`.

| | distal active, 44 012 | HK promoters, 2 140 from HRT Atlas | other promoters | background |
|---|---|---|---|---|
| H3K27ac share UI → HCMV | 0.059 → 0.035 | 0.026 → 0.022 | 0.103 → 0.103 | 0.811 → 0.840 |
| H3K27ac median log2FC | **−0.91** | −0.28 | −0.14 | |
| ATAC share UI → HCMV | 0.167 → 0.135 | 0.050 → 0.064 | 0.200 → 0.279 | 0.582 → 0.521 |
| ATAC median log2FC | **−0.58** | +0.36 | +0.44 | |

The H3K27ac drop sits on distal elements. If it was a general normalisation shift or a general drop of ChIP enrichment
like FRiP, promoters would fall the same way, but they are almost stable, −0.14 for other promoters and −0.28 for
housekeeping ones. With normalisation to housekeeping promoters the distal drop is still about −0.6 log2. The lost
distal share of H3K27ac, −0.024, goes into the background, +0.029, so this is signal lost on enhancers and not moved
to induced elements.

For ATAC the distal loss of accessibility relative to promoters is about −1 log2, so it is not true that
accessibility is mostly kept. The absolute level can not be known without spike-in. And a correction from
5 December 2026 after step 16: the absolute ATAC values per class, distal −0.58 and promoters +0.36 to +0.44, do not
reproduce between replicates. Over 4 replicate pairs distal gives from −0.17 to −0.93 and promoters from +0.11 to
+0.83, because UI rep1 has a high background. Only the differential is stable, −1.02 [−1.05; −0.99]. So one can not say
that accessibility flows from enhancers to promoters, the gain on promoters is not confirmed. For H3K27ac the
differential of −0.77 [−0.81; −0.73] is stable. See section 3.1 of the step 16 README.

A small global part is possible, housekeeping promoters lose H3K27ac by −0.28 and 91 % of those regions go down, but it
is about three times smaller than the distal effect. A constant per library does not change the slopes of the step 7
models, only the intercept, so the relative conclusions of step 7 do not depend on normalisation. Also UI ATAC rep1 is
clearly worse by signal in regions, background 0.66 against 0.50 for rep2.

## Stage 2b, planned after the job

The plan was to recompute `dAct` on the same 44 012 elements from host normalised bigWigs and repeat the key models of
step 7. If the viral read fraction in ATAC and H3K27ac is small, below about 10 %, or if the H3K27ac drop stays after
host normalisation, then the artefact version is gone and the global drop is real. If the drop disappears, the global
shift is technical, but the relative comparisons like E-box against AP-1, neighbourhood and the landscape penalty
itself, which is computed at fixed covariates, are hardly touched, and this would need to be shown. We also wanted to
see if housekeeping promoters lose signal with host normalisation, which would point to competition for a coactivator
pool rather than a technical reason. This stage was not done because stage 1 did not finish, and step 16 took over the
question.
