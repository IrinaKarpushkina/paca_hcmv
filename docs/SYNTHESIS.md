# What we found, the whole story

This is the synthesis of the project as of December 2026, after all steps from 1 to 24. Numbers and caveats for
every point are in the README of the step. An older Russian version of this text from 5 December is
`SYNTHESIS_2026-12-05.md`, but some things there were later corrected by step 24, so please read this one.

## The question and the short answer

We asked how distal elements that are active before infection and have no TEAD1 are related to the drop of
TEAD1 dependent genes, when the TEAD1 loss is the same. Our hypothesis H1 was buffering, more alternative
elements should mean a weaker drop.

H1 did not hold and the sign is opposite. How vulnerable a gene is depends on the number of distal elements it
relies on, and not on which factor sits on them. Infection lowers the productivity of all distal elements, so a
big landscape is not a reserve but a liability. The mechanism of the paper, the loss of TEAD1, reproduces and is
right, it is just one of the axes.

The main effect is β for ln(1+n) = −0.225 [−0.268; −0.183] in step 7, and the TEAD1 share of the input is not
significant. Flexible models like GBM and deep sets in step 13 see the same and do not find the H1 interaction
either. Models on raw tracks in step 14, without any peak calling or element linking, learn the same penalty. And
it reproduces on independent data, NHDF TT-seq and total RNA at 72 and 96 h in step 3, and single cell HFF in step
15 where 5 of 6 preregistered predictions held. In step 24 we also checked that it is not made by the shrinkage
of the authors DESeq2, our own unshrunk estimate is −0.210 [−0.256; −0.164], that matching genes at equal total
activity without any regression still shows that more elements is worse, and that a permutation null inside
compartment deciles gives z = +7.6.

## When the penalty switches on

Late HCMV genes are expressed only after the viral DNA is replicated and immediate early genes before that, so
the ratio of late to IE genes inside a cell tells the stage of infection independent of how much viral RNA there
is. At equal viral load the penalty is already full in cells where the IE program dominates, in one bin it is
even the strongest, −0.146 vs −0.084. The idea that accumulated viral genomes work as a sink for coactivators
predicted the opposite. So it is about early events, viral proteins or an immediate cell response, and not the
amount of viral DNA. Together with step 15, where the penalty appears with the virus and then saturates, this
looks like a switch that is turned on at the start of infection. PRO-seq in step 24 agrees, the same slope is
already there at 4 hours, before TEAD1 is lost.

PRO-seq also told us where the penalty sits. Polymerase in the gene body drops by −0.172, at the pause by −0.092
and the pausing index goes up by +0.080, while a technical null made of two uninfected libraries gives only
−0.018. So the problem is release of polymerase into the gene and not its loading.

## Where the penalty is weaker

Where the viral genome physically touches a host chromosome in Hi-C, the penalty almost disappears, −0.11 vs
−0.49. This holds on five response measures including NHDF TT-seq at 72 h, which are the same cells and the same
hour as the Hi-C. It survives the E1 compartment with its own interaction, a pseudo virus built from host
chromosomes even in mock where there is no virus, expression level, and replication timing in step 24, where the
interaction even grows from +0.189 to +0.215. All four infected Hi-C libraries give the same sign.

From the virus side the result is negative but measured. Profiles of 10 kb windows of the viral genome correlate
at the ceiling that counting noise allows, 0.99 in both replicates. There is no address delivery from a piece of
virus to a piece of host, the virus acts as one object.

In step 19 we first thought that near the virus distal contacts are kept. Step 24 corrected this. The effect of
viral proximity on element to gene contact depends on distance, +0.216, +0.183, +0.085 and −0.154 going from near
to far, and the sign flips at 127 kb while the median element sits at 218 kb. At the same time polymerase on
elements near the virus is higher at every distance. So the virus does not switch far elements off, it
disconnects them from their genes. The prediction from our report that Pol II should fall on promoters near the
virus was tested and failed, these promoters actually gain polymerase.

## What decides if a gene is hit

The first thing is the promoter. A gene whose promoter is bound by GABPA, NRF1 or YY1 loses much less per element.
By real ChIP-Atlas binding it is +0.281 for GABPA, +0.207 for NRF1 and +0.223 for YY1, all reproduced on three
responses. With none of these factors the penalty is −0.304, with one −0.146, with both GABPA and NRF1 −0.087,
and in NHDF TT-seq it is not different from zero. The interaction with promoter GC is zero, −0.004, so this is not
GC bias, and in a joint model binding pushes the motif out completely. Our reading is that a gene with a promoter
that can start by itself does not need the distal supply and loses almost nothing when it goes.

The second thing is the composition of the landscape. Of fifteen factors with real ChIP in fibroblasts none marks
vulnerable elements the way TEAD1 does, there is no second TEAD1. But CTCF works the other way, the more elements
of a gene are occupied by CTCF the weaker the penalty, +0.153 in HS68 and +0.120 in NHDF, and it is the only one
that holds in a model with all others. Promoter and CTCF protections add up, they do not interact. YAP1 looked like
a separate axis at first, but its binding lies almost fully inside TEAD1 elements, 36 % vs 0.5 %, and inside the
TEAD1 class it adds nothing. So it confirms the Hippo axis but is not a new one.

We also asked if viral proteins could work as alternative transcription factors on elements that lost TEAD1.
They dont seem to. IE2 does not prefer these elements, the sign is opposite in standard ChIP and zero in DFF-ChIP,
and the apparent rescue at gene level, +0.363, is beaten by a sham Pol II track, +0.536.

## Groups of genes, bystanders and programs

Splitting genes into resistant and vulnerable by model residuals inside quartiles of landscape size in step 17
is reproducible and makes sense biologically, resistant genes are mostly basic metabolism and vulnerable ones are
fibroblast identity genes. Bystander cells, that is uninfected cells in an infected culture, have a small penalty
too, but interferon does not explain it, the difference between ISG thirds is −0.002, even though interferon
changes the general response. So the general infection response and the landscape penalty are different things.
On the level of Hallmark programs in step 23 the median number of elements of a program against its response
gives ρ = −0.52, EMT falls the most and oxidative phosphorylation goes up, and TNF-α signalling has the same big
landscape but does not fall, which fits the promoter story.

## How this fits the papers

Sayeed et al. in eLife 2024 are right that TEAD1 loss brings down its targets, we reproduce it. But what happens to
a gene depends not only on its enhancers, but also on whether its promoter needs them at all and on what its
landscape is made of. They did not look at viral contacts. Rosencrance and Walsh in Nat Commun 2025 described host
Hi-C and the viral contig, but did not connect contact with the virus to the fate of genes or to landscape size.
Our step 19 is a new axis on their own data, and the idea that the virus steals resources from its neighbours is
not supported by our data, the sign is the other way.

## What stays open

We still dont know the physical reason why distal elements lose productivity, this would need p300, BRD4 or Pol
II ChIP or H3K27ac with spike-in during infection. The direction of the link between contact and transcription
needs a perturbation experiment. Whether being near the virus is a cause or a consequence of protection is only a
correlation, it would need a labelled virus or a replication inhibitor. The cascade TEAD1 to TWIST1, TCF4 and
PRRX1 stays on motif level, because ChIP for these factors in fibroblasts just does not exist in ChIP-Atlas. And
our data come from different cells and genome builds, chromatin from HS68 on hg19, Hi-C from NHDF on hg38 and
single cell from HFF, we removed this as much as we could but not fully.
