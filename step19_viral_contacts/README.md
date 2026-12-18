# Step 19. Contacts of the viral genome with host chromatin (5 December 2026)

**Question.** Irina asked: "can we see which functional regions the virus harms and which ones it helps?"
These are two different questions, and we answer both.

1. **From the side of the virus.** Do different parts of the viral genome land on different parts of the host
   genome, or does the virus behave as a single object? If the parts differed, one could speak about targeted
   delivery of viral proteins to particular places in the host genome.
2. **From the side of the host.** Is proximity to the viral genome related to the fate of a gene during
   infection, and above all to the **penalty for the size of the distal landscape** (the main result of the
   project: β at ln(1+n) ≈ −0.23 … −0.49)?

Data: NHDF Hi-C from Rosencrance & Walsh (GEO GSE284783), assembly hg38 plus the contig `chrTB40E`
(236 482 bp). We used `GSM8693337_HiC01` (mock, 72 h), `GSM8693338_HiC02` (HCMV, 72 h) and
`GSM8693350_HiC16` (HCMV, 96 h). Computed on DANA (`cscc-cpu-p`), environment
`/nfs-stor/irina.karpushkina/sw/conda/envs/hcmv`.

## Design

* **trans** contacts between every host 100-kb bin and the viral contig (resolution along the virus is 10 kb).
* The contacts of a bin are normalised to its *cis* coverage from step 12, which is also where the **E1**
  compartment comes from.
* A gene is assigned to a bin by its TSS (hg38, Ensembl 110); landscape features and responses come from
  step 17.
* Five responses: HS68 48 h (`dRNA`) and four NHDF responses, TT-seq and total RNA at 72 and 96 h.
  **TT-seq 72 h is the same cells and the same hour as the Hi-C**, so it matches the contact data exactly in
  condition.

Scripts: `90_viral.py` (contact map), `91_viral_stats.py` (noise ceiling and regressions),
`92_trans_control.py` (the "pseudo-virus" control), `93_matched_cells.py` (all five responses),
`94_fig.py` (figure), `95_elements.py` (elements and promoters).

## Result 1. The viral genome behaves as a single object

| | HCMV 72 h | HCMV 96 h | mock 72 h |
|---|---|---|---|
| virus-host contacts | 3 610 031 | 1 124 430 | **70** |
| share per single 10-kb viral window | 3.8–6.3 % | 3.8–6.3 % | — |
| correlation of profiles between windows | 0.602 | 0.331 | — |
| ceiling set by counting noise (Spearman–Brown) | 0.607 | 0.336 | — |
| **ratio** | **0.99** | **0.99** | — |

Comparing correlations naively makes no sense without a ceiling: 0.6 can be read as "similar" and as "not
really". So the ceiling was measured directly. The counts of one and the same window are split in half at
random, the halves are correlated with each other, and the result is corrected back to full depth with the
Spearman–Brown formula. **The correlation between different windows is exactly equal to that ceiling (0.99 in
both replicates).** Parts of the viral genome therefore cannot be distinguished by where they land: the virus
contacts the host as one body.

Mock gives 70 contacts over the whole genome, a clean negative control showing that the signal is not a
mapping artefact.

**What this means for interpretation.** There is no targeted "viral region to host region" delivery in these
data. The question "which parts of the virus do harm" therefore has no answer at the level of Hi-C, and the
question "whom does the virus harm and whom does it help" has to be asked from the side of the host, which is
what we do below.

## Result 2. Next to the viral genome distal elements keep working

The key number of the project is β at ln(1+n), the "penalty for the size of the distal landscape". It depends
sharply on how much a given stretch of chromosome contacts the viral genome:

| response | penalty where there is little virus | where there is a lot of virus | interaction ln(1+n) × contact |
|---|---|---|---|
| HS68, 48 h | −0.492 [−0.559; −0.424] | **−0.110** [−0.176; −0.045] | +0.197 [+0.146; +0.247], p = 2·10⁻¹⁴ |
| NHDF TT-seq, 72 h *(the Hi-C cells)* | −0.484 [−0.553; −0.415] | −0.280 [−0.353; −0.207] | +0.101 [+0.050; +0.152], p = 1·10⁻⁴ |
| NHDF TT-seq, 96 h | −0.430 [−0.500; −0.361] | −0.271 [−0.343; −0.200] | +0.087 [+0.036; +0.138], p = 9·10⁻⁴ |
| NHDF total, 72 h | −0.421 [−0.490; −0.352] | −0.148 [−0.215; −0.080] | +0.155 [+0.103; +0.208], p = 7·10⁻⁹ |
| NHDF total, 96 h | −0.411 [−0.485; −0.337] | −0.132 [−0.205; −0.059] | +0.147 [+0.092; +0.203], p = 2·10⁻⁷ |

Every model contains the E1 compartment, the expression level and the pseudo-virus at the same time, and
**each of them is given its own interaction with ln(1+n)**. The interaction with viral contact survives
everywhere; the interaction with E1 is nowhere significant (−0.02 … −0.04), and neither is the one with the
pseudo-virus (−0.03 … +0.03).

The response of the gene itself is also linked to contact: +0.18 log2 per unit of contact (HS68) and +0.22
(NHDF TT-seq 72 h), that is, genes in "viral" territory fall less.

### Control: this is not simply "a bin that contacts a lot of partners"

The main threat to the conclusion is that "contact with the virus" merely marks bins that are prone to any
trans contact at all (open chromatin, the centre of the nucleus). We therefore built a **pseudo-virus**: the
same procedure, but with the host chromosomes chr2, chr12 and chr18 in place of the viral contig. The
pseudo-virus was computed both in the infected file and **in mock, where there is no virus at all**.

| | effect on the response (with E1, expression, size) | interaction with ln(1+n) |
|---|---|---|
| contact with the virus | **+0.182** [+0.134; +0.230] | **+0.197** p = 2·10⁻¹⁴ |
| pseudo-virus (from mock) | −0.019 [−0.062; +0.024] | −0.007 p = 0.76 |
| pseudo-virus (from the infected sample) | +0.025 [−0.018; +0.068] | +0.033 p = 0.12 |

The pseudo-virus does nothing. The effect is specific to the real viral genome.

*A caveat about the figure.* Looked at **on its own**, the pseudo-virus does show a weak slope across terciles
(−0.43 → −0.27): it correlates with the real contact (ρ ≈ 0.3–0.37) and partly reproduces it. In the joint
model that slope moves entirely to contact with the virus. These are the dashed lines in the figure, and they
should not be read as an effect in their own right.

### Link to the gene groups of step 17

In the top quartile of landscape size (Q4), **resistant** genes contact the virus more than **vulnerable**
ones: +0.207 [+0.141; +0.272] (HCMV 72 h) and +0.163 [+0.103; +0.223] (HCMV 96 h), adjusted for compartment
and expression, p < 0.001. In Q1 there is no difference (+0.04, p = 0.3). The split into resistant and
vulnerable genes, which step 17 found from the residuals of the model, therefore partly coincides with the
physical position of the gene relative to the virus, and it does so exactly where the penalty is largest.

## Result 3. Near the virus distal elements are spared and promoters are not

Genes are the end product; to understand the mechanism one has to look at the elements themselves. The HS68
elements (hg19) were placed into hg38 bins through their offset from the TSS of their own gene
(`95_elements.py`; within a few hundred kb of the gene the offset is constant, so for 100-kb bins this is
equivalent to a liftover). 36 166 of the 36 514 distal elements and 6 912 promoters received a contact value.

Coefficient at contact with the virus, adjusted for the initial strength of the element, GC, CpG o/e, distance
to the TSS and compartment:

| what is measured | distal with TEAD1 | distal without TEAD1 | promoters |
|---|---|---|---|
| Δ H3K27ac | **+0.126** [+0.111; +0.142] | **+0.101** [+0.082; +0.119] | **−0.051** [−0.064; −0.037] |
| Δ ATAC | +0.024 [+0.002; +0.046] | +0.014 [−0.014; +0.042] | −0.013 [−0.026; −0.001] |
| Δ TEAD1 | +0.043 [+0.026; +0.059] | 0 (by construction) | +0.005 [−0.006; +0.016] |

Medians across contact terciles (Δ H3K27ac): distal with TEAD1 −1.51 → −1.09, distal without TEAD1
−1.03 → −0.55. Distal elements without TEAD1 in the top third by contact even **gain** accessibility
(median ΔATAC +0.25 against −0.24 in the bottom third).

**The signs are opposite, and that is the main point.** Promoters and distal elements here lie **in the very
same 100-kb bins**, so the difference cannot be an artefact of compartment, mappability or coverage: whatever
distorts a bin would distort both types equally. Next to the viral genome the balance shifts away from
promoters and towards distal elements.

This refines the result of step 8 (a robust difference: distal elements lose roughly 1.0 log2 more than
promoters). The difference is not constant along the genome: near the virus it shrinks, far from it it is
largest.

Preserved acetylation explains **part** of the gene-level effect but not all of it: adding the mean ΔH3K27ac
of a gene's elements to the model lowers the contact coefficient from +0.166 to +0.134, that is, by about one
fifth. The rest does not go through H3K27ac, and most likely goes through the productivity of the contact
itself.

Finally, the virus spares elements with TEAD1 slightly **more** than those without it (contact × TEAD1
interaction for ΔH3K27ac +0.041 [+0.028; +0.053], p = 8·10⁻¹¹). But this really is only "slightly": it spares
both classes, so the effect is not about TEAD1 but about being distal as such, exactly like the main
conclusion of the project.

## What this means biologically

The intuition that "the virus is a sink for coactivators, so things should be worse next to it" **is not
supported: the sign is the opposite.** Where the viral genome is physically close, genes with a large distal
landscape lose almost nothing (−0.11 against −0.49).

A plausible explanation is that the HCMV replication compartments are places into which Pol II, p300/CBP and
Mediator are drawn, and that host chromatin at their periphery stays transcriptionally active. A distal
element next to such a hub keeps delivering what it delivers; an element far from it does not. This agrees
with the general picture of the project: infection lowers the **productivity** of distal elements rather than
their number, and lowers it the more, the further the element is from the working machinery.

> **Refined by step 24 (6 December 2026), item B1.** The statement that "distal contact is preserved near the
> virus" holds only for the near part of the landscape. Once an explicit interaction with the distance from
> the element to its gene is put into the model, the effect of viral proximity on contact runs as follows:
> **+0.216** (< 20 kb), **+0.183** (20–50 kb), **+0.085** (50–150 kb) and **−0.154** (> 150 kb); the
> interaction is −0.235, p = 2.4·10⁻¹⁴⁴, and the sign changes at **127 kb**. The median element-to-gene
> distance is **218 kb**, so for a typical element contact near the virus is lost **more** than usual. The
> first pass did not see this because elements near the virus sit systematically closer to their genes
> (correlation −0.294) while contact depends strongly on distance (−0.454), and unaccounted distance flipped
> the sign.
>
> The correct statement is: **the virus does not switch distant elements off, it disconnects them from the
> gene.** Step 24, item B2, showed this directly: polymerase on elements near the virus is elevated at **all**
> distances (+0.246 / +0.316 / +0.205 / +0.275), so the elements stay active and what is lost is the link.

Result 3 adds an important detail: it is specifically the **distal** elements that gain near the virus, while
promoters in those very same bins lose more than usual. If p300/CBP is in surplus around the viral
"factories", acetylation goes to distal chromatin, and promoters, which need free Pol II and a
pre-initiation complex more than they need acetyl, end up losing out because Pol II there is busy with the
virus.

> **Tested in step 24 and not confirmed.** PRO-seq (GSE113394) and Pol II ChIP (GSE185618) have now been
> analysed. Near the virus promoters **do not lose polymerase, they gain it**: +0.051 at the pause and +0.108
> in the gene body (technical null +0.008, n.s.). Elements gain more, +0.256. The acetylation deficit at
> promoters near the virus is real, but it is **not a polymerase deficit**; the explanation that "Pol II there
> is busy with the virus" is not supported by the data. What does remain true is the difference between
> promoter and element: near the virus an element gains roughly five times more than a promoter.

The original wording of the prediction was: in infected cells, Pol II ChIP or PRO-seq should show a drop of
Pol II at promoters near the virus while H3K27ac on the neighbouring enhancers is preserved.

Together with steps 17 and 18 this gives:

* the penalty switches on **early**, before viral DNA replication (step 18);
* it is the stronger, the **more** distal elements a gene has (steps 7, 13–15);
* and it is almost abolished **where the viral genome is nearby** (step 19).

The last point is a new axis that is in neither Sayeed et al. nor Rosencrance & Walsh: the former did not look
at contacts with the virus at all, and the latter described host Hi-C and the viral contig but did not connect
contact with the fate of genes, let alone with the size of the distal landscape.

## Caveats

* **Different cells.** Contact is measured in NHDF (72/96 h), whereas the main response `dRNA` is from HS68
  (48 h) and the landscape features are from HS68 as well. This is addressed as far as it can be: the effect
  reproduces in NHDF TT-seq at 72 h, that is, in the same cells and at the same hour as the Hi-C (the
  interaction is weaker, +0.10 against +0.20, but the sign and the significance are the same).
* Contacts are **not normalised by Knight-Ruiz**: for trans contacts with a single short contig KR is
  unstable, so we used `NONE` with a correction for the cis coverage of the bin. Absolute contact values are
  therefore not interpreted, only the ordering of bins.
* Hi-C is averaged over a population of cells, while infection is highly heterogeneous (steps 15, 18).
  "Contact" is an average over cells carrying different loads.
* Correlation, not causation: we cannot distinguish "the virus lands where chromatin is robust anyway" from
  "proximity to the virus protects". A direct test would be a labelled virus with imaging, or infection in the
  presence of a replication inhibitor.
* Splitting the virus into 10-kb windows is a convention: the viral contig is the linear TB40/E genome, and
  the terminal repeats give reduced coverage in the outermost windows.

## Files (`results/`)

| file | content |
|---|---|
| `fig_viral_contacts.png` | figure: the penalty across contact terciles plus window profiles against the ceiling |
| `viral_host_matrix_<lab>.tsv.gz` | matrix of host 100-kb bin × viral 10-kb window |
| `viral_window_profile_corr_<lab>.tsv` | correlations of host profiles between viral windows |
| `host_bins_viral_<lab>.tsv.gz`, `host_bins_pseudo_<lab>.tsv.gz` | contact and pseudo-contact per bin, with E1 |
| `genes_viral_<lab>.tsv.gz`, `genes_pseudo_<lab>.tsv.gz` | genes with contact, the groups of step 17 and the responses |
| `matched_mock72_r1.tsv` | summary of the interactions across the five responses |
| `elements_viral_<lab>.tsv.gz`, `promoters_viral_<lab>.tsv.gz` | elements and promoters with contact and deltas |
| `report_*.txt` | full logs of all scripts |

## How to run

```bash
P=python   # the hcmv environment from environment.yml; run from the repository root
R=step19_viral_contacts/results
D=_data_local/geo/GSE284783
$P step19_viral_contacts/scripts/90_viral.py $D/GSM8693338_HiC02.hic inf72_r1 $R
$P step19_viral_contacts/scripts/90_viral.py $D/GSM8693350_HiC16.hic inf96_r2 $R
$P step19_viral_contacts/scripts/90_viral.py $D/GSM8693337_HiC01.hic mock72_r1 $R
$P step19_viral_contacts/scripts/91_viral_stats.py inf72_r1 $R
$P step19_viral_contacts/scripts/91_viral_stats.py inf96_r2 $R
$P step19_viral_contacts/scripts/92_trans_control.py $D/GSM8693337_HiC01.hic mock72_r1 $R
$P step19_viral_contacts/scripts/92_trans_control.py $D/GSM8693338_HiC02.hic inf72_r1 $R
$P step19_viral_contacts/scripts/93_matched_cells.py mock72_r1 $R
$P step19_viral_contacts/scripts/94_fig.py inf72_r1 $R   # inf72_r1 is the variant used in the report (pseudo-virus control of the same sample)
$P step19_viral_contacts/scripts/95_elements.py inf72_r1 $R
```

`94_fig.py` takes the label of the sample whose pseudo-virus control is to be drawn: it reads
`genes_pseudo_<label>.tsv.gz`, so `inf72_r1` draws the pseudo-virus of the infected 72 h sample itself, which
is the version shown in the report, while `mock72_r1` would draw the pseudo-virus of the mock.
