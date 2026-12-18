# Step 20. The penalty in bystanders is not interferon

Done on 5 December 2026.

## Question (plan item 3.4)

Step 15 found a small penalty for the size of the distal landscape in bystanders, the cells of an infected culture
whose viral RNA is no higher than background (about −0.03 log2 against −0.12 … −0.17 in infected cells). Where does
it come from? There are two explanations:

* a **paracrine signal**: the neighbours secrete interferon, and it rewires regulation in an uninfected cell;
* an **unnoticed early infection**: the cell is already infected, but its viral RNA is still too low to be seen.

They differ in what the penalty should track: the interferon score of the cell, or its residual viral RNA.

Data and QC are exactly as in steps 15 and 18 (GSM5029518, HFF, Merlin; 11 771 cells, of which 5 441 are bystanders
and 843 are reference cells). The interferon score is the share of UMI on the genes of
`HALLMARK_INTERFERON_ALPHA_RESPONSE` and `HALLMARK_INTERFERON_GAMMA_RESPONSE` (221 of 224 genes found in the matrix),
taken as log2 of that share per 10⁴ host UMI. The script is `scripts/100_bystanders.py`.

## Checking the score itself

| Cell group | Interferon score (median) | Viral fraction | Viral UMI |
|---|---|---|---|
| reference (uninfected culture) | 7.25 | 0.0095 | 203 |
| **bystanders** | **9.23** | 0.0104 | 182 |
| infected | 8.09 | 0.0689 | 1434 |

The score behaves as it should: the interferon response is **highest in bystanders** and lower in infected cells.
HCMV is known to suppress interferon signalling in the cell it has infected, but it cannot stop the neighbours from
switching it on. Among bystanders the score is weakly anticorrelated with residual viral RNA (Spearman −0.21). The
score therefore measures what it is meant to measure, and the bystanders really do see the infection.

## Result: the penalty does not track interferon

β for ln(1+n) by tercile:

| Split | Lower third | Upper third | Difference |
|---|---|---|---|
| by interferon score | −0.028 [−0.043; −0.012] | −0.029 [−0.060; +0.002] | −0.002 [−0.036; +0.033] |
| by residual viral RNA | −0.025 [−0.052; +0.002] | −0.041 [−0.061; −0.021] | −0.016 [−0.049; +0.018] |
| by score among the bystanders with the **lowest** viral RNA | −0.019 [−0.038; −0.000] | −0.028 [−0.065; +0.010] | −0.008 [−0.051; +0.034] |

The penalty in bystanders is flat, about −0.03, and **does not grow with the interferon score**. Along residual viral
RNA there is a weak slope in the expected direction (−0.025 → −0.041), but the confidence interval of the difference
includes zero.

Interferon does **affect the cell**, only in a different way: bystanders with a high score show a clearly stronger
overall shift in expression (median response −0.083 against −0.045). Interferon changes what genes do in general, but
it **does not create a dependence on the size of the distal landscape**. That is a useful separation: the general
response to infection and the landscape penalty are different things, and the second does not reduce to the first.

## What follows from this

Neither explanation was clearly confirmed. The interferon one is ruled out: at equal viral RNA the penalty does not
depend on the interferon score. The unnoticed infection version remains possible, but the data do not prove it,
because the slope along residual viral RNA is of the same order as the width of the interval.

The honest wording for the report: **bystanders do have a small penalty, it is not explained by interferon, and these
data are not powerful enough to attribute it to residual infection.** Telling the two apart needs a marker of
infection that does not depend on the amount of viral RNA, for example a reporter or IE1 staining.

## Caveats

* The effects here are small (0.02 to 0.04 log2) and comparable to the width of the intervals. This is a low power
  test, and its negative result rules out only the strong version of the interferon hypothesis.
* A bystander is defined by a background threshold on viral fraction, the 95th percentile of the reference barcode, as
  in step 15; with a different threshold the composition of the group would change.
* The intervals of the differences are approximate: the groups are computed on the same genes, so the responses are
  correlated.
* The landscape features were measured in HS68 while the cells are HFF (see the caveats of step 15).

## Files (`results/`)

| File | Contents |
|---|---|
| `penalty_bystanders.tsv` | β for the size of the distal input across the nine bystander groups |
| `cells_bystanders.tsv.gz` | cells with their interferon score and classes |
| `report_bystanders.txt` | the full log |

## How to run

```bash
P=python   # hcmv environment from environment.yml, run from the repository root
$P step20_bystanders/scripts/100_bystanders.py \
   step18_infection_stage/results \
   step15_single_cell/inputs/predefined_gene_sets.tsv \
   _data_local/ext/h.all.v7.0.symbols.gmt \
   step20_bystanders/results
```
