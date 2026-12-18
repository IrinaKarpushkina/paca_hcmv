# Step 16. Trying to break the coactivator competition hypothesis

Vadim Gvozdev, 5 December 2026 with additions on 9 December.

The hypothesis was that the HCMV genome is a competing consumer of a shared nuclear pool of coactivators like p300/CBP,
BRD4 and Mediator. The goal of this step was not to confirm it but to separate the mechanism from normalisation
artefacts and to solve a contradiction between one common k and the idea that strong elements are protected. Parts A1,
A2, A2b to A2d and A3 are done. In short, A1 shows that only class differentials are identifiable and k is not. A2
rejects the protection of strong elements, the sign is opposite. A2d shows that CTCF from the same cells has no drop
with strength. A2b and A2c show that at equal strength distal elements lose 0.9 to 1.0 log2 more than promoters and
about half of that gap is tied to GC, partly a GC bias of libraries. A3 shows that GABPA and YY1 promoter protection holds
at equal enhancer dependence and with GC controls.

## 1. What data and normalisation we have

| What | Source | Processing from GEO metadata, checked on 5 December 2026 |
|---|---|---|
| ATAC HS68, UI and HCMV, 2 replicates each | GSE254734, GSM8056975–78 | ENCODE ATAC pipeline v2.2.0, Bowtie2 to **hg19 only**, Picard dedup, `bamCoverage --normalizeUsing BPM --binSize 10` |
| H3K27ac ChIP HS68, UI and HCMV, 2 each | GSE254736, GSM8056987–90, antibody ab4729 | ENCODE ChIP pipeline v2.2.0, Bowtie2 to **hg19 only**, Picard dedup, BPM, bin 10 |
| peak sets, conservative overlap | GSE254734 and GSE254736 | MACS2 then ENCODE IDR or overlap |

Per replicate bigWigs are in `_data_local/bw/GSM*.hg19.bw` and the pooled ones are used by step 1. The normalisation in
steps 1 to 8 is everywhere the BPM from GEO. A host reads only renormalisation, stage 2b of step 8, was not done and is not
needed, because with alignment only to hg19 it differs from BPM by one constant per library.

**There is no spike-in.** The GEO protocols have neither exogenous chromatin nor a spike-in antibody, and there is no
other quantitative anchor either, input is not in the bigWigs and total acetylation was not measured. The only internal
anchor are region classes that we *assume* are stable, the promoters. This is an assumption and not a measurement.

The viral read fraction from our cluster job on a hybrid hg19 plus TB40/E index, first 20 million spots at q30, is 0.60
and 0.61 for HCMV ATAC and 0.37 and 0.38 for HCMV H3K27ac, or 0.50 and 0.35 without the MAPQ filter.

## 2. What this changes in the three objections

The compositional artefact in the form it was raised does not apply, but in a general form it stays. Viral reads are
not in the BPM denominator because GEO aligned only to hg19, so the expected purely viral shift for our data is **0** and
not log2(1 − φ). A shift of log2(1 − φ) would appear only with normalisation to all reads, −1.35 for ATAC and −0.68 for
H3K27ac, and neither promoters at −0.14 nor distal elements at −0.91 sit on that line. The coincidence of −0.91 with
log2 k = −1.0 and log2(0.5) mixed different assays, since −0.91 is H3K27ac and for H3K27ac the counterfactual shift would
be −0.62 to −0.68. What stays is that BPM is closed over the host genome, so a uniform change of all host signal is
invisible and only the difference between classes is identifiable. So the composition robust quantity is the
differential distal minus promoters.

k was never derived from ChIP. In step 11 k was fitted on RNA with ΔRNA = Xb + log2[(1 + kr)/(1 + r)] and r = E/(cP),
where E is total **HiChIP contact** and not an H3K27ac change. ChIP normalisation does not affect k, the RNA normalisation
constant goes into the intercept and k is set by the contrast between genes with small and big r. So refitting k on a
composition robust signal makes no sense literally, and instead we checked if k is identifiable at all and if it agrees
with the stable ChIP differential.

The plateau and k are one number. The top decile of ΔRNA, −0.90, and log2 k = −1.0 describe the same tail of the same HS68
data. And the tail itself is barely observed, in model S1 only 5 % of genes have r > 4, and in the top r decile the model
value log2[(1 + kr)/(1 + r)] is −0.74 and not −1.0, so k is an extrapolation of the asymptote.

About one k against protection of strong elements, step 11 already showed that k is **not** one number. It depends on
TEAD1 loss, 0.65 against 0.43 with p = 2·10⁻¹¹, and on a CGI promoter, 0.61 against 0.31. Homogeneity was only checked
over input composition like AP-1 or E-box and never over baseline element strength. The direct test of that is A2.

## 3. A1 results

Scripts are `scripts/50_a1_element_differential.py` and `scripts/51_a1_k_identifiability.py`, about a minute each on a
normal computer.

### 3.1. Differential per region class

Regions are as in step 8, 44 012 active distal elements, 17 204 other promoters and 2 140 housekeeping promoters at TSS ±
1 kb, taking the top half of each class by UI signal. The estimate is the mean over 4 UI times HCMV replicate pairs, with a
95 % CI from a hierarchical bootstrap over replicate pairs and then regions, B = 1000. In the split version the selection
uses one UI replicate and log2FC the other, which protects from regression to the mean.

| Assay | Quantity | selection as in step 8 | split selection |
|---|---|---|---|
| H3K27ac | distal | −0.91 [−0.92; −0.89] | −0.88 [−0.89; −0.87] |
| H3K27ac | other promoters | −0.14 [−0.17; −0.11] | −0.14 [−0.17; −0.11] |
| H3K27ac | HK promoters | −0.28 [−0.33; −0.23] | −0.27 [−0.32; −0.23] |
| H3K27ac | **distal minus other promoters** | **−0.77 [−0.81; −0.73]** | **−0.74 [−0.78; −0.70]** |
| H3K27ac | distal minus HK promoters | −0.63 [−0.69; −0.57] | −0.61 [−0.66; −0.55] |
| ATAC | distal | −0.55 [−0.95; −0.17] | −0.55 [−0.93; −0.17] |
| ATAC | other promoters | +0.47 [+0.10; +0.83] | +0.47 [+0.10; +0.83] |
| ATAC | **distal minus other promoters** | **−1.02 [−1.05; −0.99]** | **−1.02 [−1.04; −0.99]** |

The H3K27ac differential of −0.74 to −0.77 is stable over replicate pairs and selection, and regression to the mean added
only about 0.03 to the −0.91. The absolute ATAC values per class do **not** reproduce between replicates, distal goes from
−0.17 to −0.93 and promoters from +0.11 to +0.83, while the differential stays within 0.04. The reason is UI rep1 ATAC
with background 0.66 against 0.50 in step 8. So any claim about absolute ATAC change is wrong and only the differential
can be used. The anchor matters too, against housekeeping promoters the distal H3K27ac loss is −0.61 to −0.63 and against
other promoters −0.74 to −0.77.

![A1](results/fig_a1_element_differential.png)

### 3.2. Is k identifiable

We reproduced the step 11 model exactly, in HS68 k = 0.499, 0.208 and 0.581 with AIC −191.1, −257.8 and −139.2. The 95 % CI
is from the likelihood profile and from a gene bootstrap, B = 400. The k values implied by H3K27ac are 2^−0.91 = 0.53 for
the raw distal drop and 2^−0.77 = 0.59 for the stable differential.

| Set | Specification | AIC | k with profile CI | bootstrap CI | genes with r > 4 | 0.53 in CI | 0.59 in CI |
|---|---|---|---|---|---|---|---|
| HS68 | S1 contact over P | −191 | 0.50 [0.45; 0.55] | [0.43; 0.57] | 5.0 % | yes | **no** |
| HS68 | S2 contact without P | **−258** | 0.21 [0.08; 0.33] | [0.02; 0.33] | **0.1 %** | no | no |
| HS68 | S3 ABC over P | −139 | 0.58 [0.53; 0.63] | [0.51; 0.66] | 4.7 % | yes, borderline | yes |
| NHDF total 72 h | S1 | −660 | 0.64 [0.58; 0.70] | [0.55; 0.72] | 3.8 % | no | yes |
| NHDF total 96 h | S1 | −181 | 0.61 [0.55; 0.68] | [0.53; 0.70] | 2.8 % | no, borderline | yes |
| NHDF TT 72 h | S1 | −1333 | 0.46 [0.43; 0.50] | [0.40; 0.54] | 3.6 % | no | no |
| NHDF TT 96 h | S1 | −540 | 0.53 [0.48; 0.58] | [0.44; 0.61] | 3.0 % | yes | yes |

The full table of 15 rows is `results/a1_k_fits.tsv` and the profiles are in `results/a1_k_profile.tsv`. The in CI columns
use the profile deviance at the nearest grid node with a step of 0.025, so borderline cases may cross 3.84 on a finer grid.

![A1b](results/fig_a1_k_profile.png)

k depends on the specification more than on the data, in HS68 it is 0.21, 0.50 or 0.58. The best specification by AIC, S2,
gives k = 0.21, but only 0.1 % of its genes are in the saturated regime, so the asymptote is not observed and k is pure
extrapolation. In S1 k = 0.50 fits the **raw** distal H3K27ac drop, 0.53, and does **not** fit the composition robust
differential, 0.59. Over five sets in S1 k goes from 0.46 to 0.64 and the stable 0.59 is inside the CI only in three of
five. So the earlier claim that two independent estimates agree, k ≈ 0.5 from the model and −0.91 from H3K27ac, is
withdrawn. It relied on one of three specifications, not the best one by AIC, and on an H3K27ac value that depends on the
anchor.

### 3.3. Verdict of A1

Formally k from the stable H3K27ac, 0.59 [0.57; 0.60] with a CI from ChIP only, is outside the profile CI of k from RNA,
0.50 [0.45; 0.55] for S1 in HS68. But a numeric recomputation of the RNA results of steps 1 to 13 is not needed, because the
plateau, decile medians, the input size β and the benchmarks do not depend on ChIP normalisation, k is fitted on RNA and
contact. What had to be fixed were the wordings where k or −0.91 are presented as absolute or as an independent
confirmation. Ira fixed them in the interim report figure caption, in the step 11 notes, in the step 8 README and in
`PROJECT_SUMMARY.md`.

## 4. A2, does baseline element strength protect

Script `scripts/52_a2_occupancy_curve.py` with modes `features`, `fit H3K27ac 8`, `fit ATAC 8` and `figure`, about 35
seconds per assay.

### 4.1. Setup

In competition for a pool the occupancy is θ = sF/(1 + sF). When the free pool drops from F to fF the retention of an
element is r = f(1 + u)/(1 + fu), with u = x/x₅₀, where x is the mock signal and x₅₀ one free scale. The hypothesis needs
**f < 1**, weak elements lose the share f and saturated ones almost nothing.

The outcome y is log2 HCMV/UI in BPM minus the median of other promoters of the same replicate pair, and every model has a
free shift because the absolute level is not identifiable. We use split replicates, x from UI replicate k and y from HCMV j
against the **other** UI replicate, over 4 replicate pairs. All models control for GC, CpG o/e, log width and log number of
neighbours within ±12.5 kb. Mappability is not controlled because we had no track for it.

The models are M0 flat, M1c competition with f in (0, 1) which is the hypothesis itself, M1 the same form with free f, M2
which is M1 with f per element class from step 10, not looped, private, shared or SE with 23 145, 10 746, 6 990 and 3 131
elements and a common x₅₀, Mmix a mixing with background like a drop of enrichment where retention falls with strength,
and Mspl a free spline as a ceiling for any shape. We compare cross validated likelihood over 5 folds of whole
chromosomes, with SE from paired differences on elements. As a parametric null, data are simulated with *uniform*
retention and negative binomial count noise calibrated on the replicates of each condition, since HCMV has fewer host
reads. Depth, pseudocount and the Jensen effect act the same as in real data, 8 simulations per assay.

### 4.2. Results

| | H3K27ac | ATAC |
|---|---|---|
| **M1c, hypothesis f < 1, minus M0**, ΔCVLL over 4 pairs | 0, −94, 0, 0, f hits 1 | 0, 0, 0, 0, f hits 1 |
| M1 free f minus M0 | +6 929 to +6 999, SE ≈ 111 | +1 112 to +2 497, SE 43–63 |
| f in M1 with 95 % CI | 5.36 to 5.46, CI of each pair ±0.18 | 2.19 to 3.55 |
| the same on the null, noise without biology, ΔCVLL and f | +1 378 to +1 567, 1.58 to 1.66 | +74 to +117, 1.06 to 1.14 |
| M2 minus M1, element classes | +0.1 to +5.1, SE 3.4–3.9 | −4.2 to −1.4, SE ≈ 1.8 |
| Mmix minus M1 | −177 to −242 | −15 to −303 |
| Mspl minus M1 | +34 to +40, SE ≈ 9 | +18 to +69 |
| retention range over strength deciles 1 to 10, centred | +0.29 to −0.25, null +0.18 to −0.16 | +0.38 to −0.20, null +0.03 to −0.02 |

In sensitivity checks with pseudocounts of 0.01 and 0.2 and only elements above the 20th strength percentile, f > 1
everywhere, 3.7 to 6.4 for H3K27ac and 2.1 to 8.2 for ATAC, with ΔCVLL from +800 to +10 700. The reliability of log x between
UI replicates is 0.93 for H3K27ac and 0.98 for ATAC, and noise in x weakens the slope but does not flip its sign.

![A2](results/fig_a2_occupancy_curve.png)

### 4.3. Verdict of A2

The criterion was that if M0 is not worse than M1c, the pool is not limiting and the nice part of the hypothesis falls
off. It is met. The shrinking pool version with f < 1 does not beat the flat model in any of the 8 combinations of assay and
replicate pair, and f goes to the border of 1. The sign is opposite, retention **falls** with baseline strength, strong
elements lose more and weak ones less. Depth noise and pseudocount draw the same sign but weaker, about 60 % of the range
for H3K27ac, 0.34 of 0.54 log2, and about 10 % for ATAC, 0.05 of 0.58. The rest is far outside the null in all replicate
pairs and all sensitivity checks.

Element classes add nothing beyond strength, M2 ≈ M1. On the element level SE and shared elements are not protected, at
the same strength their f lies inside the CI of other classes, 5.5 to 5.7 against 5.4 to 5.5 for H3K27ac and 3.0 to 3.3
against 3.2 to 3.6 for ATAC in pairs with UI rep1. So the protection of SE genes and genes with shared elements on RNA
seen in step 10 does not go through keeping H3K27ac or ATAC. The drop of enrichment shape Mmix is almost as good as the
free saturating M1. The picture looks like a flattening of the landscape where strong peaks lose proportionally more.

### 4.4. What it means and what stays unresolved

Falling retention with strength fits two explanations that we can not tell apart on these data. One is technical,
titration of the reagent by the viral genome. The antibody or Tn5 is spent on viral chromatin, 37 % and 60 % of reads, host
enrichment drops, signal mixes with background and strong peaks lose more. In form this is competition for a limited pool,
only the pool is the assay reagent and not coactivators. The other is biological flattening of the landscape, where strong
enhancers including cooperative BRD4 and Mediator dependent ones lose more, which is the opposite of protection of strong
elements. One argument against the purely technical one was already in A1, other promoters are strong peaks and with pure
background mixing they would lose the most, but they lose only −0.14. A2b and A2d below test this further.

### 4.5. A2b and A2c, distal against promoters at equal strength, and GC bias of libraries

Scripts `scripts/53_a2b_matched_strength.py` for 1 and 2 kb windows and `scripts/54_a2c_gc_bias.py`, about 1.5 minutes per
window size.

We used windows of **equal width**, 1 and 2 kb, around the centre of a distal element and around a TSS, so the signal per
bp is comparable. Strength in mock comes from one UI replicate and log2 HCMV/UI from the other, over 4 pairs. Matching uses
20 equal sized strength bins with at least 30 elements of each class, and a strength times GC version with 10 × 5 cells of
at least 20 each. The CI is a bootstrap of elements inside a class, and the table gives the estimate averaged over 4 pairs
with the widest CI bounds over pairs.

For the GC bias we took 30 000 background windows of 5 kb that are at least 5 kb from any UI ATAC element and any TSS, so
there are no enhancers and no coactivators. The slope of log2 HCMV/UI on GC in background is the library bias, and its
curve over GC bins was subtracted from peaks.

| | H3K27ac, 1 kb | ATAC, 1 kb | H3K27ac, 2 kb | ATAC, 2 kb |
|---|---|---|---|---|
| distal minus promoters, no matching | −0.90 | −0.80 | −0.85 | −0.71 |
| **at equal strength** | **−1.01 [−1.04; −0.97]** | **−1.03 [−1.05; −1.01]** | −0.97 [−1.01; −0.94] | −0.90 [−0.93; −0.88] |
| at equal strength after removing background GC bias | −0.85 [−0.89; −0.81] | −0.65 [−0.79; −0.52] | | |
| at equal strength **and** GC | −0.45 [−0.47; −0.43] | −0.42 [−0.44; −0.39] | −0.53 [−0.55; −0.51] | −0.48 [−0.50; −0.46] |
| regression with class, strength spline and GC | −0.43 [−0.45; −0.40] | −0.43 [−0.50; −0.36] | −0.52 [−0.54; −0.50] | −0.50 [−0.57; −0.43] |
| HK promoters minus other promoters, same regression | 0.00 | −0.02 | +0.06 | 0.00 |

| Slope of log2 HCMV/UI per +0.1 GC, strength as covariate | H3K27ac | ATAC |
|---|---|---|
| background, the library bias | +0.20 [+0.17; +0.24] | +0.30 [+0.22; +0.38] |
| distal | +0.52 [+0.49; +0.55] | +0.54 [+0.48; +0.59] |
| promoters | +0.35 [+0.33; +0.38] | +0.23 [+0.22; +0.25] |
| distal after removing background | +0.37 [+0.36; +0.38] | +0.25 [+0.11; +0.39] |
| promoters after removing background | +0.21 [+0.18; +0.24] | −0.04 [−0.14; +0.06] |

![A2b](results/fig_a2b_matched_strength.png)

![A2c](results/fig_a2c_gc_bias.png)

The distal loss does not come down to strength. At equal mock strength distal elements lose 0.9 to 1.0 log2 more than
promoters over the whole shared strength range and in both assays. Matching even **widens** the gap, because promoters are
stronger and strong peaks lose more as in A2. The fall of retention with strength is seen in promoters as well, so the
strength effect is common to all peaks and the gap between classes is a separate effect. Reagent titration acts through
strength the same way on any peaks, so it can not explain the gap at equal strength. This is the main argument that the
distal loss is biology and not assay technique, although class specific technique like different fragment lengths or
nucleosome positioning at TSSs is not excluded by this.

The library GC bias exists and is visible, +0.20 to +0.30 log2 per +0.1 GC in background, so infected libraries are
enriched for GC fragments. It explains 30 to 55 % of the GC slope inside distal elements and almost all of the slope of ATAC
promoters. The GC protection that is left in distal elements is real and nonlinear, the curve goes up steeply at GC above
0.5, outside the background range of 0.36 to 0.42 by IQR. These are CpG rich distal elements, probably promoter like ones
with unannotated TSSs or CGIs, and they behave closer to promoters.

So the distal specific loss is somewhere between −0.42 to −0.53, if GC is counted fully as not class, and −0.65 to −0.85,
if only the measured library bias is removed. Matching on GC probably over matches, since high GC is part of what makes a
promoter a promoter. In all variants the gap is negative with narrow CIs, and the −0.77 of A1 sits inside this range. For
the text we suggest saying that at equal mock strength distal elements lose 0.9 to 1.0 log2 more than promoters, about half
of the gap is tied to GC content, and of that 0.15 to 0.4 log2 is library GC bias. Housekeeping promoters do not differ from
other promoters at equal strength and GC, −0.02 to +0.06, so there is no separate housekeeping protection on chromatin.

### 4.6. A2d, CTCF ChIP as an assay control

Is the fall of retention with strength in A2 a property of active chromatin, or of any ChIP from infected cells through
crosslinking, sonication, cell death or FRiP drop? CTCF binding hardly depends on coactivators, and since the series has no
input controls, GSE254741 has 30 samples with only ChIP, ATAC, HiChIP and RNA, CTCF is the only control we have. We used
the per replicate CTCF bigWigs GSM8056991–94 and 57 885 UI CTCF peaks from the conservative overlap, with windows of ± 250
bp around the summit. Method, models and null are the same as A2, and `scripts/56_ctcf_assay_control.py` imports the
functions of `52_a2_occupancy_curve.py`.

| | H3K27ac | ATAC | **CTCF** |
|---|---|---|---|
| overall shift, median log2 HCMV/UI | −0.91 for distal | −0.55 for distal | −0.24 for all peaks |
| retention range, strength decile 1 to 10 | +0.54, a drop | +0.58, a drop | **−0.17, not monotonic, a weak rise for the strongest** |
| the same on the null | +0.34 | +0.05 | +0.06 |
| M1 free f minus M0, ΔCVLL over 4 pairs | +6 929 to +6 999 | +1 112 to +2 497 | +1 to +264, **on the null +139 to +206** |
| f in M1 | 5.4–5.5 | 2.2–3.6 | not identified, 0.0 to 2.4 with CI up to 15 |
| reliability of log strength between UI replicates | 0.93 | 0.98 | 0.98 |

![A2d](results/fig_a2d_ctcf_control.png)

CTCF has no fall of retention with strength, the curve is within noise without a monotonic trend. So A2 is a property of
active chromatin, H3K27ac and accessibility, and not a general property of ChIP in infected cells, and general cell level
technical reasons are out.

We also counted viral reads in CTCF with `scripts/55_ctcf_control.sbatch`, first 20 million spots of each run, bowtie2
`--local` on hg19 plus TB40/E at q30. In UI CTCF they are 0.05 % and 0.06 % with 16.8 and 16.4 million nuclear host reads
of 20 million. In HCMV CTCF, two runs per replicate, they are **73 % and 69 %**, with 9.8 and 11.2 million host reads of
40 million. For comparison HCMV H3K27ac had 37–38 % and ATAC 60–61 %. So in CTCF libraries viral chromatin takes **more**
reads than in H3K27ac and ATAC, and still CTCF shows no flattening. The idea that viral chromatin in the library causes loss
of enrichment and strong peaks lose more does not work as a general ChIP mechanism. We can not strictly exclude titration
of the H3K27ac antibody specifically, since antibodies differ in capacity, but the simplest technical explanation of A2 is
no longer supported. As a consequence for A3, the GABPA motif CCGGAAG and the YY1 motif AA.ATGGCG are GC rich, so promoter
GC and CpG must be covariates there.

## 5. A3, GABPA and YY1 promoters at equal enhancer dependence

Script `scripts/57_a3_gabpa_yy1.py`, 15 seconds. Motifs are the same k-mers as in step 11 in a window of −250 to +50 from
the TSS on hg19.2bit, found in 1 376 of 6 995 genes, 20 %, GABPA in 15 % and YY1 in 6 %. Enhancer dependence is log(E/P),
with E the total HiChIP contact and P = √(H3K27ac·ATAC of the promoter) + 0.05, and deciles of log(E/P) are monotonic in
E/(P + E) for any scale. Base covariates are as in step 11. After A2c we added GC controls, GC and CpG o/e of the motif
window, promoter GC at ± 1 kb, CGI and **GC of the mature mRNA** from the exons of the longest NM_ transcript, because the
library GC bias of RNA acts on fragments. CIs are HC3.

Genes with a motif are a bit less enhancer dependent, log(E/P) 4.67 against 5.09, and richer in CpG in the motif window,
0.84 against 0.71, while promoter GC, CGI and mRNA GC hardly differ.

| Outcome | residual protection at equal E/(P+E), base | with GC controls | motif × window size log(1+n), base | with GC controls |
|---|---|---|---|---|
| HS68 | +0.21 [+0.16; +0.26] | **+0.15 [+0.10; +0.21]** | +0.19 [+0.10; +0.27] | **+0.19 [+0.11; +0.27]** |
| NHDF total 72 h | +0.18 [+0.13; +0.23] | +0.16 [+0.11; +0.21] | +0.12 [+0.04; +0.20] | +0.12 [+0.04; +0.20] |
| NHDF total 96 h | +0.18 [+0.13; +0.23] | +0.16 [+0.10; +0.21] | +0.10 [+0.02; +0.18] | +0.09 [+0.01; +0.17] |
| NHDF TT 72 h | +0.19 [+0.15; +0.24] | +0.15 [+0.10; +0.19] | +0.17 [+0.10; +0.25] | +0.16 [+0.09; +0.24] |
| NHDF TT 96 h | +0.17 [+0.12; +0.22] | +0.16 [+0.11; +0.21] | +0.12 [+0.04; +0.20] | +0.11 [+0.03; +0.19] |

With size measured as total contact the interaction is weaker but has the same sign, +0.04 to +0.09 after GC controls, and
the CI excludes 0 in 4 of 5 sets, all except NHDF total 96 h. Inside terciles of motif window GC the interaction is
positive everywhere and strongest in the top tercile, HS68 +0.30 [+0.16; +0.45], while in the bottom tercile the CI includes
0 in all sets because few genes with a motif have low GC.

![A3](results/fig_a3_gabpa_yy1.png)

The rule was that if the CI of residual protection includes 0 we drop the point. It does not. At equal enhancer dependence
and with all GC controls, genes with GABPA or YY1 promoters fall by 0.15 to 0.16 log2 less, the same in HS68 and in all four
NHDF sets, and the weaker input size penalty stays as well. So GABPA and YY1 stay a **separate fact**, they are not just a
retelling of more enhancer dependence means a stronger drop, and they do not come down to GC. This is protection on the RNA
level, on chromatin housekeeping promoters do not differ from others at equal strength and GC, and promoters with the motif
were not checked on chromatin directly. Motifs are consensus k-mers and not PWMs, and 20 % of genes with a motif is too few
to look for nonlinearity. For the competition hypothesis this fact is neutral, because built in activators that make a
promoter insensitive to enhancers, as in Bergman 2022, predict protection under **any** mechanism that lowers enhancer
output and not only under pool competition.

## 6. How this connects to steps 17 to 24

A3 agrees with step 21, which used JASPAR PWMs at −900 to +300 and binding from ChIP-Atlas. There promoter protection also
holds with GC controls, its size times promoter GC interaction is −0.004 [−0.046; +0.037]. Step 21 adds that the signal is
carried by GABPA, an ETS factor, and NRF1, while YY1 works only by binding, +0.22, and not by motif. Our joined k-mer flag
for GABPA or YY1 mostly reflects GABPA, and NRF1 was not tested here.

A2d agrees with step 22, where CTCF protects genes with +0.153 in HS68. CTCF peaks are not flattened by strength during
infection and lose little, −0.24, and in step 22 CTCF elements keep H3K27ac, ATAC and contact. Both results are about the
stability of CTCF bound chromatin.

The A4 plan was a single cell fit with a common v₅₀. Its main question, whether the genome works as a sink or whether it is
about viral proteins, was closed by step 18. At equal viral load the penalty is already full in IE dominated cells before
viral DNA replication and does not grow with load, and PRO-seq in step 24 B2 sees the penalty on Pol II release already at 4
hours. So the idea that the viral genome is a sink for a shared pool is not supported, and the global fit would add little.

Competition for a pool on the element level from A2 also does not fit step 19F, where elements near the viral genome
**keep** H3K27ac. A local sink would predict the opposite, more loss near the sink. Together with A2, where strong elements
are not protected and f < 1 is no better than a flat model, the version of a limited shared pool shared out by strength is
supported neither by shape, nor by space, nor by time. That is why in the synthesis we describe both protections, promoter
and CTCF, more carefully as independence from enhancer input rather than independence from coactivator supply.

## 7. Predictions that these data can not test

Conservation of acetylation mass, as in what enhancers lost went to the virus or to promoters, can not be tested because BPM
normalises host signal to its own sum, so mass is conserved by construction, and the viral share of H3K27ac reads, 37 %, is
a read fraction and not acetylation mass per cell. That needs spike-in like ChIP-Rx or SNAP-CUTANA. For the same reason any
absolute drop of H3K27ac or ATAC, including the statement that promoters are intact, can not be tested, promoters do not
fall only means their share of host signal does not change. The absolute value of f in A2 is not identifiable either, only
the shape over strength and differences of f between classes. Separating genome as sink from viral proteins with 48 h HS68
ChIP and ATAC is impossible since both give the same differential, and step 18 did it with single cell data instead. An
independent confirmation of k through H3K27ac is not possible because k depends on the specification more than on the data
and the asymptote is almost not observed. And the nature of falling retention with strength, reagent titration against
biological flattening, is partly solved by the CTCF control and by the distal gap at equal strength, but only input,
spike-in or FRiP from BAM files would close it.

## 8. How to reproduce

From the repository root with the project environment:

```bash
python step16_coactivator_competition/scripts/50_a1_element_differential.py 1000
python step16_coactivator_competition/scripts/51_a1_k_identifiability.py step16_coactivator_competition/results 400 4
python step16_coactivator_competition/scripts/52_a2_occupancy_curve.py features
python step16_coactivator_competition/scripts/52_a2_occupancy_curve.py fit H3K27ac 8
python step16_coactivator_competition/scripts/52_a2_occupancy_curve.py fit ATAC 8
python step16_coactivator_competition/scripts/52_a2_occupancy_curve.py figure
python step16_coactivator_competition/scripts/53_a2b_matched_strength.py 1000
python step16_coactivator_competition/scripts/53_a2b_matched_strength.py 2000
python step16_coactivator_competition/scripts/53_a2b_matched_strength.py figure
python step16_coactivator_competition/scripts/54_a2c_gc_bias.py
sbatch step16_coactivator_competition/scripts/55_ctcf_control.sbatch   # on a cluster, only for the viral read fraction
python step16_coactivator_competition/scripts/56_ctcf_assay_control.py 8
python step16_coactivator_competition/scripts/57_a3_gabpa_yy1.py
```

The per replicate CTCF bigWigs are in the data manifest so `make data` gets them, and the CTCF peak file
`GSE254736_CTCF_ChIP_HS68_UI.conservative_overlap.hg19.narrowPeak.gz` comes with `make data-paper`. Script 56 looks for it in
`_data_local/bw/`, so copy or link it there.

## Files

| File | What |
|---|---|
| `results/a1_region_signal_per_rep.tsv.gz` | 63 356 regions times 8 libraries, BPM per bp |
| `results/a1_distal_per_rep.tsv.gz` | 44 012 active distal elements times 8 libraries, the input of A2 |
| `results/a1_pairings.tsv`, `a1_summary.tsv`, `report_a1_element_differential.txt` | section 3.1 |
| `results/a1_composition_expectation.tsv` | φ and the counterfactual shift log2(1 − φ) |
| `results/a1_k_fits.tsv`, `a1_k_profile.tsv`, `report_a1_k_identifiability.txt` | section 3.2 |
| `results/a2_element_features.tsv.gz` | GC, CpG o/e, width, neighbours and element class from step 10 |
| `results/a2_{H3K27ac,ATAC}_models.tsv`, `_sensitivity.tsv`, `_null.tsv`, `_binned.tsv`, `report_a2_*.txt` | section 4 |
| `results/a2b_w{1000,2000}_*`, `report_a2b_w*.txt` | section 4.5, strength matching |
| `results/a2c_*`, `report_a2c_gc_bias.txt` | section 4.5, GC bias |
| `results/a2d_ctcf_*`, `report_a2d_ctcf.txt` | section 4.6 |
| `results/a3_gabpa_yy1.tsv`, `a3_within_decile.tsv`, `report_a3_gabpa_yy1.txt` | section 5 |
| `results/fig_*.png` | all figures |
