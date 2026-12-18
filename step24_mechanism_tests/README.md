# Step 24. Mechanism tests and closing the remaining gaps (6 December 2026)

**Why.** This step carries out the gap-closing plan of 6 December 2026 (the plan itself is in the git
history). The plan had four blocks: **A** - make sure that the main result of the project is not an artefact
of data processing; **B** - get at the mechanism through independent public data; **C** - test an alternative
explanation; **D** - close internal inconsistencies. Each item is listed below with its outcome. All numbers
are in `results/report_*.txt`, and the figures are `results/fig10_mechanism.png` (figure 3 of the report) and `results/fig11_checks.png`.

In short: **the main result survived every check of blocks A and D**, and block B supplied something the
project did not have before - an indication of where exactly in the transcription cycle the penalty for
landscape size is paid. Irina's hypothesis that viral proteins act as alternative transcription factors **was
not confirmed**.

---

## A. Is the main result an artefact?

### A1. Our own DESeq2 without shrinkage (`160_unshrunk_hs68.py`)

The headline number of the project, β at `ln(1+n)` = −0.225, was fitted on the authors' table (eLife supp11),
which was produced with `betaPrior = TRUE, lfcThreshold = 1`, that is, on **shrunk** LFCs. Shrinkage pulls
weakly expressed genes towards zero, and landscape size correlates with expression, so part of the slope could
in principle have been induced by the processing.

The response was rebuilt from the authors' own Salmon quantifications (GSE254735, four libraries) with no
shrinkage at all. Two departures from the authors' pipeline are stated outright: `tximport` was reimplemented
in Python as `countsFromAbundance = "lengthScaledTPM"`, and DESeq2 here is `pydeseq2` (a port; there is no R
on this machine). Both were checked by correlation against the authors' table before any conclusion was drawn.

| | value |
|---|---|
| Pearson (authors' shrunk values vs our MLE) | **+0.950** |
| Spearman | **+0.983** |
| β on the shrunk values | −0.224 |
| β on our MLE | **−0.210 [−0.256; −0.164]** |

The penalty is present in all four expression quartiles and is **strongest in the top one**, whereas shrinkage
affects the bottom one. Conclusion: −0.225 is not an artefact of `betaPrior`.

### A2. Number of elements at equal activity, by matching (`161_matching.py`)

The sharpest claim of the project is that at equal total activity more elements is worse. It rested on a joint
regression in which the two predictors correlate at **0.90**, which is exactly the case where a regression
cannot be trusted. So it was redone without any regression: pairs of genes from the same expression decile
whose total activity differs by no more than 0.05 on the log scale and whose number of elements differs by at
least a factor of 1.5.

| response | median (more elements − fewer) | Wilcoxon |
|---|---|---|
| dRNA (HS68) | **−0.161** | significant |
| TT-seq 72 h | **−0.252** | significant |
| total 72 h | **−0.214** | significant |

The mirror test (at an equal number of elements, more activity is better) gives **+0.053 / +0.117 / +0.119**.
Both halves point the expected way, so the joint regression was telling the truth and the sentence can go into
the report as plain text.

### A3. Elements or units (`162_stitching.py`)

Elements lying within 12.5 kb of each other were stitched into single units (the super-enhancer convention).
Putting both elements and units into one model gives:

| | elements | units |
|---|---|---|
| separately | −0.225 | −0.270 |
| together | **−0.055 (the interval includes 0)** | **−0.209** |

**The obligation is carried by the units, not by individual peaks.** This matters methodologically: the result
does not depend on how many peaks the peak caller found. The direct comparison of "one large region against
scattered ones" at equal total activity is significant in NHDF (+0.169 and +0.133 in favour of the
concentrated landscape) and borderline in HS68 (+0.059, p = 0.15).

---

## B. Mechanism

### B1. Contact against distance (`140_contact_vs_virus.py`, `140b_diagnose.py`, `140c_distance.py`)

The first pass produced a contradiction: by terciles it looked as though contact is better preserved near the
virus, while the model with covariates said the opposite. The diagnostic (`140b`) found the culprit,
`log_dist`: elements near the virus sit systematically closer to their genes (correlation −0.294), and contact
depends strongly on distance (−0.454). The problem was solved with an explicit interaction with distance.

| distance to the gene | effect of viral proximity on contact |
|---|---|
| < 20 kb | +0.216 |
| 20–50 kb | +0.183 |
| 50–150 kb | +0.085 |
| > 150 kb | **−0.154** |

The interaction is −0.235, p = 2.4e−144, and the sign changes at **127 kb**. The median element-to-gene
distance is **218 kb**, so for a typical element contact near the virus is lost more than usual. The wording
of step 19, "the productivity of distal contact is preserved", is wrong and must be replaced by "the near part
of the landscape is preserved, the far part is lost more than usual".

### B2. Nascent polymerase (`181_proseq.py`)

Everything the project has measured so far is RNA. RNA cannot say **where** a gene loses: fewer polymerases
loaded, or the same loading with polymerase that never leaves. PRO-seq can.

Data: GSE113394, HFF (human foreskin fibroblasts, the same lineage as HS68), hg38. Two DMSO pairs: 96 h Towne
against uninfected (the primary comparison) and 4 h TB40/E against uninfected (the early control). Three
windows per gene, on its own strand: pause (TSS −50…+300), body (TSS +500…+10000), pausing index = pause −
body.

**The limitation is stated outright:** there is no spike-in; each library is scaled to the total signal over
host promoter bodies, so all absolute levels are arbitrary. Every test here is a slope or an interaction,
which a global multiplier can neither create nor destroy.

**The technical null.** The two **uninfected** libraries of the two experiments were compared with each other.
Their depths differ more than in any real pair, so the check is stricter than it needs to be. Slope against
landscape size: −0.009 (p = 0.47) for the body, −0.013 for the pause, −0.004 for the index. The null is clean.

| | loading (pause) | elongation (body) | pausing index |
|---|---|---|---|
| 96 h | −0.092 | **−0.172** | **+0.080** |
| 4 h | −0.079 | **−0.166** | **+0.086** |
| technical null | +0.012 | −0.018 | +0.029 (n.s.) |

**The landscape penalty sits on polymerase release, not on loading.** Polymerase reaches the promoter almost
as before but does not move into the gene body. This is not trivial: the classical role of an enhancer is
precisely loading.

**The penalty is already fully present at 4 hours.** By that time the virus has done none of the things the
mechanism of the paper rests on: no TEAD1 loss, no H3K27ac rearrangement. The penalty is therefore not paid
through late chromatin rearrangement but immediately, through what the incoming particle brings and through
competition for the shared pool of polymerase and coactivators. TEAD1 loss is a separate, later axis.
**Caveat:** the 4 h and 96 h pairs come from different experiments with different strains and share no mock,
so a batch effect cannot be ruled out entirely; but the technical null used one of the same libraries and gave
zero.

**A discrepancy with B1.** Polymerase on elements near the virus is elevated at **all** distances: +0.246
(< 20 kb), +0.316 (20–50), +0.205 (50–150), +0.275 (> 150 kb), against a null of +0.05. Contact, by B1, is
preserved near the virus only out to ~127 kb. The virus does **not switch off** distant elements - it
**disconnects** them from the gene. The limiting step is not the activity of the element but the link.

### B3. Viral proteins on host elements (`191_viral_tf.py`)

A test of Irina's hypothesis: viral proteins act as alternative transcription factors on host enhancers,
taking over the places vacated by TEAD1. For that to hold, three things must be true at once: occupancy above
background; **higher** occupancy on the elements that lost TEAD1; and protection of those elements.

Data: GSE193026 (IE2-GFP, two standard ChIP replicates and a high-resolution DFF-ChIP, plus a Pol II ChIP from
the same series as an accessibility control) and GSE185618 (UL87, plus an uninfected/infected Pol II ChIP pair
in HFF). IE2 does not exist in an uninfected cell, so there is no mock; its role is played by two controls:
the same element shifted 500 kb along its own chromosome, and the Pol II ChIP, that is, the hyper-ChIPability
of open active chromatin.

**1. Above background: yes.** Median log2(element/background): IE2 rep1 +0.554, rep2 +0.293, DFF +0.080,
UL87 +0.297. But the Pol II ChIP gives +0.486, which is comparable, and the two IE2 replicates agree with each
other at only ρ = 0.599, which is the ceiling for everything below.

**2. Does it go where TEAD1 left? No.** The hypothesis predicts a negative coefficient at `dT`. We obtained
+0.044 and +0.021 (standard ChIPs, i.e. the sign **opposite** to the prediction) and −0.002 (n.s.) in the
DFF-ChIP, which has the better resolution. With the Pol II control the coefficients fall by another half. Split
by the presence of a TEAD1 peak in the uninfected cell, the answer is zero.

**3. Does it protect? No.** The standard ChIPs give large positive values (dK27 +0.328, dATAC +0.640), but the
DFF-ChIP gives zero and a negative value (dK27 +0.009 n.s., dATAC −0.171). The disagreement between two
versions of the same antibody is the signature of the open-chromatin confounder.

**4. The sham control settles the matter.** At the gene level the interaction "landscape size × fraction of
the landscape with IE2" is positive (+0.363 / +0.316 / +0.426), which looks like rescue. But the same
calculation with the **Pol II ChIP in place of IE2** gives **more**: +0.536 / +0.384 / +0.504. With both in the
model the sham holds +0.491 while IE2 drops to +0.176 (p = 0.04).

**Conclusion: the hypothesis is not supported.** IE2 is detectable on the host's distal elements, but it does
not prefer the elements that lost TEAD1, and its apparent protective effect is reproduced by a non-viral
track. This is not proof of absence (the IE2 ChIP was done in a different system at a different time), but the
available data do not support the hypothesis.

**A by-product: independent confirmation of B2.** The Pol II ChIP pair (a different lab, a different assay)
gives an effect of viral proximity that is the same at all distances: +0.107 / +0.096 / +0.108 / +0.119.
PRO-seq gave the same result at +0.25. Two assays, two labs, one conclusion.

---

## C. Alternative explanation

### C1. Replication timing (`150_repli_timing.py`)

The objection: viral genomes land in late-replicating chromatin, in which case everything in step 19 is simply
replication timing. UCSC track `wgEncodeFsuRepliChipImr90WaveSignalRep1`; the hg38 bins were lifted to hg19
with `pyliftover`.

Replication timing does correlate with viral contact, at **+0.746**, so the objection is not empty. But the
viral interaction in the model does not fall - it **grows** once replication timing is included: +0.189 →
+0.215 (dRNA), +0.089 → +0.135 (TT-seq 72 h). The interaction of replication timing itself is weakly negative.
Step 19 survives.

---

## D. Internal inconsistencies

### D1. Additivity of the protective factors (`141_additivity.py`)

The promoter and CTCF protect independently: +0.170 and +0.566 separately, the same values together, and the
three-way interaction is not significant (p = 0.29…0.37). The four corners: −0.325 / −0.035 / −0.111 / +0.031.

The first pass contradicted itself because the split was taken at the median of `share_CTCF`, and that median
is **zero**. This was fixed by splitting "top quintile against zero", with a robustness check across
`n_all ≥ 1/4/8`; after the fix the CTCF effect became stronger (+1.166).

### D2. Permutation null (`170_permutation.py`)

Viral contact was shuffled 1000 times **within compartment deciles**, so the type of chromatin environment is
preserved and only "which bin is near the virus" is destroyed. Observed +0.1815 against a null of
+0.0685 ± 0.0149, z = +7.6; not one of the 1000 permutations reached the observed value (empirical p = 0.001).
For TT-seq, z = +4.6.

### D3. All Hi-C libraries (`171_replicates.sbatch`, `172_rep_consistency.py`)

The maps were also computed for the three libraries step 19 did not use (HiC06 = 72 h Rep2, HiC15 = 96 h Rep1,
HiC05 = 72 h Mock Rep2).

| | reproducibility of the profile (Spearman) |
|---|---|
| 72 h Rep1 against Rep2 | **0.973** |
| 72 h against 96 h | 0.912 |
| infected against mock | **0.020** |

The interaction has the same sign in all four infected maps: **+0.182 / +0.176 / +0.121 / +0.149** (dRNA). The
mock has no viral chromosome at all, so the model is undefined there; its value lies in the fact that its
"contact" correlates with the real one at 0.02, i.e. it is noise.

### D4. Synthesis or stability (`200_tt_vs_total.py`)

The project carried two answers that looked contradictory: the group contrast gave D = TT − total = +0.11,
while the continuous model gave −0.05. **There was no contradiction.** The group contrast was written as
"small minus large landscape", whereas the slope is per increment in the number of elements; these are the
same statement seen from two sides.

The decisive statistic, which the project lacked, is the difference of slopes with a paired bootstrap over
genes:

| | TT-seq | total | difference | bootstrap 95% |
|---|---|---|---|---|
| 72 h | −0.1979 | −0.1452 | **−0.0527** | [−0.0771; −0.0279] |
| 96 h | −0.1657 | −0.1288 | **−0.0370** | [−0.0639; −0.0101] |

The relation across deciles is monotonic (from +0.048 at one element to −0.193 at nine), so there is no
non-linearity that could justify both answers. Matching confirms it: −0.098 and −0.065.

**Conclusion:** the penalty hits **synthesis** harder than the standing pool. Total RNA **understates** it,
which agrees with B2, where the penalty turned out to lie at polymerase release.

---

## Aside: the registered prediction of the report (`182_promoter_prediction.py`)

Section 7 of the report, written before any of this, contained a prediction: if the viral "factories" hold an
excess of p300/CBP while free Pol II runs short, then Pol II ChIP or PRO-seq should show a **drop** of Pol II
at promoters near the virus. The data have now been extracted, so the prediction was tested rather than left
hanging.

| | pause at the promoter | gene body | elements |
|---|---|---|---|
| 96 h | **+0.051** | **+0.108** | +0.256 |
| 4 h | +0.093 | +0.099 | +0.100 |
| technical null | +0.008 (n.s.) | +0.030 | +0.051 |

**The prediction was not confirmed.** Near the virus, promoters do not lose polymerase - they gain it. The
acetylation deficit at promoters near the virus (result 3 of step 19) is real, but it is not a polymerase
deficit. What does remain true is the difference between promoter and element: near the virus an element gains
roughly five times more than a promoter.

---

## What this changes in the report

1. Step 19: replace "the productivity of distal contact is preserved" with "the near part of the landscape
   (< ~127 kb) is preserved, the far part is lost more than usual".
2. Everywhere the text says "number of elements", add that the effect is carried by the **number of
   independent units** (A3).
3. Add the mechanism from B2: the penalty acts on polymerase **release**, and it is already present by
   4 hours.
4. Enter the hypothesis about viral TFs (B3) as **tested and not confirmed**.
5. Write D4 as a difference of slopes with a bootstrap, not as a group contrast.

## Scripts

| script | item |
|---|---|
| `140_contact_vs_virus.py`, `140b_diagnose.py`, `140c_distance.py` | B1 |
| `141_additivity.py` | D1 |
| `150_repli_timing.py` | C1 |
| `160_unshrunk_hs68.py` | A1 |
| `161_matching.py` | A2 |
| `162_stitching.py` | A3 |
| `170_permutation.py` | D2 |
| `171_replicates.sbatch`, `172_rep_consistency.py` | D3 |
| `180_get_proseq.sh`, `181_proseq.py` | B2 |
| `190_get_chip.sh`, `191_viral_tf.py` | B3 |
| `182_promoter_prediction.py` | test of the registered prediction of the report |
| `200_tt_vs_total.py` | D4 |
| `210_fig.py` | figure 10 of this step = figure 3 of the report |
| `211_fig_checks.py` | figure 11, the checks rather than the mechanism |

## Output files (`results/`)

| file | content |
|---|---|
| `report_*.txt` | full log of every script: every number quoted above |
| `fig10_mechanism.png` | figure 10 of this step, figure 3 of the report: the B1/B2 dissociation, the penalty on nascent polymerase, D4 by decile |
| `fig11_checks.png` | figure 11: the checks of block A, D3 and B3 |
| `hs68_deseq2_unshrunk.tsv.gz`, `genes_with_mle.tsv.gz` | A1: unshrunk DESeq2 output and the gene table with the MLE responses |
| `pairs_matched_activity.tsv.gz`, `pairs_matched_number.tsv.gz` | A2: matched pairs of genes |
| `pairs_concentrated_scattered.tsv.gz` | A3: concentrated against scattered landscapes |
| `viral_effect_on_deltas.tsv`, `distance_interaction.tsv` | B1: the viral effect on the deltas and the contact × distance interaction |
| `proseq_genes.tsv.gz`, `proseq_elements.tsv.gz` | B2: PRO-seq signal per gene and per element |
| `genes_IE2.tsv.gz`, `elements_viral_tf.tsv.gz` | B3: IE2 occupancy at the gene and the element level |
| `host_bins_timing.tsv.gz`, `timing_models.tsv` | C1: replication timing per bin and the models |
| `perm_null_dRNA.tsv.gz`, `perm_null_mle_TT_72h.tsv.gz` | D2: the permutation nulls |
| `viral_norm_correlations.tsv`, `interaction_by_library.tsv` | D3: correlations between Hi-C libraries and the interaction fitted on each |

## How to run

Run from the repository root, in the `hcmv` environment. Blocks A, C and D only need tables that earlier steps
have already produced; B first downloads public coverage tracks. Each script prints its own `Usage:` line in
its docstring; `<quant_dir>`, `<cache_dir>` and `<gencode_v19.gtf.gz>` below are download locations that are
not part of the repository.

```bash
P=python                              # the hcmv environment from environment.yml
S19=step19_viral_contacts/results     # inputs produced by step 19
R=step24_mechanism_tests/results      # everything below writes here

# A. Is the main result an artefact?
$P step24_mechanism_tests/scripts/160_unshrunk_hs68.py <quant_dir> <gencode_v19.gtf.gz> <genes.tsv.gz> $R
$P step24_mechanism_tests/scripts/161_matching.py step22_other_factors/results/elements_factors.tsv.gz step22_other_factors/results/genes_factor_shares.tsv.gz $R
$P step24_mechanism_tests/scripts/162_stitching.py step22_other_factors/results/elements_factors.tsv.gz step22_other_factors/results/genes_factor_shares.tsv.gz $R

# B. Mechanism
$P step24_mechanism_tests/scripts/140_contact_vs_virus.py $S19/elements_viral_inf72_r1.tsv.gz $S19/promoters_viral_inf72_r1.tsv.gz $R
$P step24_mechanism_tests/scripts/140b_diagnose.py $S19/elements_viral_inf72_r1.tsv.gz $R
$P step24_mechanism_tests/scripts/140c_distance.py $S19/elements_viral_inf72_r1.tsv.gz $R
bash step24_mechanism_tests/scripts/180_get_proseq.sh      # PRO-seq bigWigs -> _data_local/geo/GSE113394
$P step24_mechanism_tests/scripts/181_proseq.py _data_local/geo/GSE113394 $S19/promoters_viral_inf72_r1.tsv.gz $S19/elements_viral_inf72_r1.tsv.gz $R
bash step24_mechanism_tests/scripts/190_get_chip.sh        # viral ChIP bigWigs -> _data_local/geo/chip_viral
$P step24_mechanism_tests/scripts/191_viral_tf.py _data_local/geo/chip_viral $S19/elements_viral_inf72_r1.tsv.gz $S19/promoters_viral_inf72_r1.tsv.gz $R

# C. Alternative explanation
$P step24_mechanism_tests/scripts/150_repli_timing.py $S19 <cache_dir> $R

# D. Internal inconsistencies
$P step24_mechanism_tests/scripts/141_additivity.py step21_promoter_motifs/results/genes_motifs_chip.tsv.gz step22_other_factors/results/genes_factor_shares.tsv.gz $R
$P step24_mechanism_tests/scripts/170_permutation.py $S19 $R 1000
sbatch step24_mechanism_tests/scripts/171_replicates.sbatch   # three more Hi-C libraries, written into $S19
$P step24_mechanism_tests/scripts/172_rep_consistency.py $S19 $R
$P step24_mechanism_tests/scripts/200_tt_vs_total.py step21_promoter_motifs/results/genes_motifs_chip.tsv.gz $R

# The registered prediction and the figures
$P step24_mechanism_tests/scripts/182_promoter_prediction.py $R/proseq_genes.tsv.gz $R/proseq_elements.tsv.gz $R
$P step24_mechanism_tests/scripts/210_fig.py $S19 $R $R/fig10_mechanism.png
$P step24_mechanism_tests/scripts/211_fig_checks.py $R $R/fig11_checks.png
```

Figure 10 is also one of the report figures and can be regenerated on its own with `pixi run fig3`.
