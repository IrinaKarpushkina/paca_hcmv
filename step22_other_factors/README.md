# Step 22. Which factors other than TEAD1 mark the vulnerable elements

Done on 5 December 2026.

## Question (plan item 2.1)

The paper explains the drop in expression by the loss of TEAD1 on enhancers. Our project says that a gene's
vulnerability follows the **number** of its distal elements, whether or not TEAD1 is present on them. It is then fair
to ask whether there is any other factor whose presence on an element predicts how much that element will lose.

Unlike step 21, the question here is asked with **real binding in fibroblasts** rather than with motifs: ChIP-Atlas
(hg19) offers a decent fibroblast panel, including **YAP1**, TEAD's own partner, and **EP300**. Up to 8 experiments
per factor were used, and an element counts as bound when a peak is present in at least half of the experiments.
The script is `scripts/120_factors.py`.

Factors tested: YAP1, TEAD4, EP300, BRD4, CTCF, RAD21, CEBPB, CEBPD, EGR1, SP1, EZH2, TP53, MYC, JUN, LMNA. For JUN,
MYC, LMNA, TP53 and EZH2 the overlap with our distal elements was almost zero, because there is too little fibroblast
data for them, so they were dropped.

## Result 1. At the element level, being bound almost always protects

The effect of a factor's presence on ΔH3K27ac, adjusted for the starting strength of the element, GC, CpG o/e,
distance to the TSS and the presence of a TEAD1 peak, is positive for practically all of them: SP1 +0.24, CTCF +0.22,
TEAD4 +0.20, RAD21 +0.14, EGR1 +0.12, EP300 +0.10, CEBPD +0.08, CEBPB +0.08, BRD4 +0.07.

On its own this means little: "bound by anything" usually also means "a real, well defined element", and such
elements lose less. The exception is more interesting.

**YAP1 is the only factor that does not protect at all: +0.009 [−0.007; +0.025].** It is also the only one whose
elements **lose** accessibility during infection (ΔATAC −0.062 [−0.085; −0.038]), whereas for EP300, TEAD4, BRD4,
RAD21 and CTCF accessibility is relatively preserved.

## Result 2. But YAP1 is not a separate axis, it is a subset of TEAD1

Before drawing a conclusion from this we have to check the obvious: YAP1 is a TEAD coactivator. And indeed,
**YAP1 binding lies almost entirely inside TEAD1 elements**: 36.4 % of the elements with a TEAD1 peak are bound by
YAP1, against 0.5 % of the elements without TEAD1.

Asking about the contribution of YAP1 **within** each class makes it disappear: in TEAD1 positive elements the YAP1
effect on ΔH3K27ac is −0.003 [−0.019; +0.014], and in TEAD1 negative ones it is +0.087 [−0.046; +0.221].

"An element with YAP1" is therefore a way of saying "a TEAD1 element with the coactivator sitting on it", not a
feature in its own right. Incidentally, this is an **independent confirmation of the Hippo axis from the paper**,
approached from the other side, from the coactivator and on external data, but it adds no new axis.

## Result 3. At the gene level one factor stands out robustly: CTCF

The quantity of interest is the interaction between the share of a gene's elements that carry the factor and
ln(1+n): does the composition of the landscape change the size penalty itself? The model already contains the ABC
TEAD1 share and ΔTEAD1, so the effect is measured **on top of** TEAD1.

Taken one at a time, three factors pass Bonferroni correction, and both responses agree:

| Factor | HS68, 48 h | NHDF TT-seq, 72 h | Meaning |
|---|---|---|---|
| **CTCF** | **+0.153** [+0.101; +0.204] | **+0.120** [+0.068; +0.172] | penalty **weaker** |
| YAP1 | −0.086 [−0.134; −0.039] | −0.098 [−0.146; −0.050] | penalty stronger |
| EP300 | −0.069 [−0.115; −0.023] | −0.084 [−0.131; −0.037] | penalty stronger |
| TEAD4 | +0.024 [−0.021; +0.069] | +0.002 [−0.044; +0.049] | nothing |

Putting all four into one model clarifies the picture. The YAP1 and EP300 shares are correlated with each other
(0.45) and turn out to be **one signal**, which neither of them holds confidently on its own: YAP1
−0.056 [−0.112; +0.000] and EP300 −0.035 [−0.087; +0.018] in HS68. **CTCF holds completely**:
+0.141 [+0.088; +0.193] (HS68) and +0.107 [+0.055; +0.159] (NHDF TT-seq). The TEAD4 share is not significant
anywhere.

## What it means

**The answer to question 2.1: yes, there is one such factor, and it is CTCF, but it works in the opposite
direction.** The more of a gene's distal elements are occupied by CTCF, the **weaker** the penalty for landscape
size. This makes sense and fits the project's picture well: CTCF elements are architectural, they hold loops rather
than deliver acetylation and coactivators. A gene whose landscape is mostly structural loses less during infection,
while a gene whose landscape consists of real enhancers with p300 and YAP1 loses more.

This is the same idea as in step 21, seen from another side. Step 21: a gene is protected if its promoter can start
on its own. Step 22: a gene is protected if its distal landscape is not made of coactivator dependent enhancers. Both
forms of protection are about **independence from coactivator delivery**, and both act on top of TEAD1.

One more conclusion matters for the comparison with the paper: **we found no second TEAD1.** Of the fifteen factors
tested, none marks the vulnerable elements the way TEAD1 itself does. Vulnerability is a property of the element
type, not of a factor.

## Caveats

* The ChIP comes from different fibroblast datasets in ChIP-Atlas, from different labs and at different depths.
  "Bound" means a peak in at least half of the experiments, and that threshold is arbitrary.
* All of this ChIP was done in **uninfected** cells: we annotate the starting state of an element, not what happens
  to the factor during infection.
* The positive effects of being bound at the element level almost certainly reflect in part the quality of element
  annotation rather than biology. What carries meaning is therefore the differences between factors and the gene
  level interactions, not the signs in result 1 on their own.
* For JUN, MYC, TP53, LMNA and EZH2 there is effectively no fibroblast data, so the absence of a result for them
  means nothing.
* The factor shares are correlated with each other, and these data cannot separate YAP1 from EP300.

## Files (`results/`)

| File | Contents |
|---|---|
| `elements_factors.tsv.gz` | elements annotated with every factor |
| `genes_factor_shares.tsv.gz` | genes with the share of their elements carrying each factor |
| `factor_effects.tsv` | all effects and interactions |
| `report_factors.txt` | the full log |
| `report_checks.txt` | the two self-checks on the claims of steps 19 and 22 (`121_checks.py`) |
| `fig_landscape_factors.png` | figure 4c,d of the report |

## How to run

```bash
P=python   # hcmv environment from environment.yml, run from the repository root
$P step22_other_factors/scripts/120_factors.py \
   step13_flexible_models/inputs/elements.tsv.gz \
   step13_flexible_models/inputs/genes.tsv.gz \
   _data_local/ext/chipatlas/fibpeaks step22_other_factors/results
```

The peaks are taken from ChIP-Atlas using the experiment list `experimentList.tab`, filtered on `hg19` and on a cell
type containing fibroblast / IMR-90 / BJ / WI-38 / NHDF / HFF / MRC-5.

Two more scripts run afterwards on the tables written above. `scripts/121_checks.py` produces `report_checks.txt`;
its usage is `python 121_checks.py <elements_factors.tsv.gz> <genes.tsv.gz> <out_dir>`. The figure is made by
`scripts/122_fig_factors.py`, registered as the pixi task `fig4cd`; it needs no arguments and reads `results/`
directly.
