# Step 15. Single cell HFF: predictions written before the analysis

Written on 25 November 2026 at 23:47 Dubai time, **before the single cell data was downloaded or looked at**. The fixing
commit is the first commit of this file in git, `6861cd9`, and everything done later is compared with that text. The
original was in Russian, this is a translation for the public version and the original text stays in the git history.

## Data

GEO GSM5029518 from series GSE165291, Hein and Weissman, Nat Biotechnol 2021. Primary human foreskin fibroblasts, HFF,
with HCMV Merlin, 10x 3′ v2, a time series without perturbations and two multiplicities of infection. The viral load of
a cell is the fraction of UMI from viral genes. Landscape features come from HS68, steps 1 to 13, and were fixed in
advance in `inputs/predefined_gene_sets.tsv` with md5 `73094b5f80c1aa46ff2a25920d57a14d`. It has 6 995 genes, the
quartiles of total distal HiChIP contact `size_quartile` where Q4 is the largest input, and the H1 groups, manyAlt 259
and TEAD1-only 872.

## Main analysis, fixed

Cells get standard QC on the number of genes and UMI and on mitochondrial fraction, with the threshold chosen from the
distribution before looking at gene response. Normalisation is only on host UMI, viral UMI are left out of library
size. Cells are split into bins of viral load by quantiles among infected cultures, plus mock and bystanders separately,
where bystanders are cells of infected cultures with load at the mock level. For each bin and gene we take the
pseudobulk log2 of bin CPM over mock CPM from summed UMI, only for genes expressed well enough in mock. In every bin we
fit model 2 with OLS and HC3, response ~ ln(1+n) + TEAD1 share + TEAD1 loss from HS68 + promoter, expression, length and
class. The main quantity is β_size as a function of load, the coefficient of ln(1+n), and we also report the median
difference Q4 − Q1.

## Predictions

| # | Prediction | Confirmed if | Rejected if |
|---|---|---|---|
| P1 | the input size penalty grows with viral load | β_size decreases monotonically over load bins, Spearman of β with bin rank < 0, and in the top bin it is < 0 with the 95 % CI below 0 | in the top bin β_size ≥ 0 or there is no decrease |
| P2 | bystanders and mock carry no penalty | β_size of bystanders is not different from 0, the CI includes 0 | bystanders have a penalty of the same size as infected cells, then it is an effect of the culture and not of virus in the cell |
| P3 | the shape has a threshold | in the top load bin the response over contact deciles is almost flat up to decile 6–7 and falls at 9–10 | the drop is linear over all deciles or sits in the lower ones |
| P4 | genes of the top input quartile Q4 fall more than Q1 and the gap grows with load | median Q4 − Q1 < 0 in the top bins and larger in absolute value than in the lower ones | the gap is about 0 or grows the other way |
| P5 | composition and TEAD1 do not modulate the penalty | TEAD1 share at fixed size has a CI including 0 in every bin | TEAD1 share is significant with one sign in most bins |
| P6 | the H1 contrast manyAlt − TEAD1-only is negative at high load | the sign is negative in the top bin, significance not needed because the groups are small | positive in the top bin |

P1 and P2 are the main ones. P6 is the weakest, as expected from steps 13 and 14, and its outcome does not change the
overall conclusion.

## What will not count as a confirmation after the fact

The choice of bins, QC thresholds and covariates is fixed before β_size is computed. Any change after the first look at
results, other bins, other covariates or dropping cells, is written in the step 15 README as a deviation from the plan
and shown next to the main analysis and not instead of it.

## Caveats known in advance

Landscape features were measured in HS68 and not in HFF, so what transfers is an association and not measured
chromatin. The strain is different, Merlin against TB40/E, the cell model is different and the libraries are 3′. Viral
load is at the same time the stage of infection and a compositional factor, since viral UMI reduce the number of host
UMI, so normalising only on host UMI and checking sensitivity to depth are a must. Thousands of cells are not thousands
of independent replicates, the unit of inference is a load bin inside one experiment.
