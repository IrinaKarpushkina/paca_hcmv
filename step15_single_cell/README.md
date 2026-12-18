# Step 15. Single cell HFF: the distal input penalty as a function of viral load in a cell

Done on 26 November 2026. The predictions were written and committed before the analysis in `PREDICTIONS.md`, commit
`6861cd9`. Data is GEO GSM5029518 from Hein and Weissman 2021, HFF infected with HCMV Merlin, 10x 3′ v2, two 10x lanes
that are roughly two MOIs and 8 barcode conditions that are time points. Landscape features come from HS68 in
`inputs/predefined_gene_sets.tsv` with md5 `73094b5f…`.

Scripts are `scripts/60_load_qc.py` for loading, QC and viral fraction, `scripts/61_penalty.py` for the main analysis
and `scripts/62_figure.py`.

## Deviations from the plan

These were decided after QC and before the gene response was computed. There is no mock in the data, every cell has
some background viral RNA with a viral UMI fraction of at least 0.003. So the reference is the cells of the condition
with the lowest load, barcode GFP_pBA571-62 in both lanes, at background level, that is at or below the 95th percentile
of fraction in this condition, 0.012 and 0.018. Bystanders are the cells of other conditions at the same background
level, and infected cells are above background, split into 5 quantile bins of viral fraction.

For QC we kept one cell per barcode with an assigned condition, at least 1000 host genes, and log10 host UMI and
mitochondrial fraction within 3 MAD, which leaves 11 771 of 14 514 cells. We used 5 166 genes that have landscape
features and at least 10 CPM in the reference. The response is log2 of bin CPM over reference CPM, with CPM on host UMI.
We also added a second specification with HFF expression, log CPM of the reference, as a covariate, and the results
are the same.

## Results against the predictions

| Cell group | Cells | median viral fraction | β ln(1+n) with 95 % CI | Q4 − Q1 | TEAD1 share |
|---|---|---|---|---|---|
| bystanders | 5 441 | 0.010 | −0.033 [−0.054; −0.011] | −0.06 | −0.022, n.s. |
| load 1 | 1 098 | 0.015 | −0.034 [−0.061; −0.007] | −0.06 | −0.041, n.s. |
| load 2 | 1 097 | 0.038 | −0.107 [−0.132; −0.083] | −0.26 | −0.041, n.s. |
| load 3 | 1 097 | 0.069 | −0.133 [−0.162; −0.105] | −0.28 | −0.043, n.s. |
| load 4 | 1 097 | 0.129 | −0.127 [−0.159; −0.094] | −0.29 | −0.020, n.s. |
| load 5 | 1 098 | 0.368 | −0.108 [−0.146; −0.069] | −0.29 | −0.024, n.s. |

| # | Prediction | Result | Verdict |
|---|---|---|---|
| P1 | the penalty grows with load | β goes from −0.03 in bystanders and load 1 to −0.11 to −0.13 in loads 2 to 5, Spearman over bins −0.60, and the top bin CI is below 0; the growth is a step between load 1 and 2 and then a plateau | **confirmed**, with saturation and not strictly monotonic |
| P2 | bystanders have no penalty | bystanders have a small but significant penalty of −0.033 [−0.054; −0.011], about a quarter of infected cells | **not confirmed in the strict form**, but the rejection criterion of the same size as infected is not met either |
| P3 | the shape has a threshold | in the top bin the response over contact deciles is almost flat up to the 7th, +0.32 to +0.24, and then falls, +0.13 at 8–9 and −0.16 at 10 | **confirmed** |
| P4 | Q4 − Q1 < 0 and grows with load | −0.06 in bystanders and load 1, then −0.26 to −0.29 in loads 2 to 5 | **confirmed** |
| P5 | TEAD1 share does not modulate | the CI includes 0 in all bins | **confirmed** |
| P6 | the H1 contrast is negative at high load | −0.079 [−0.192; +0.035] in the top bin and −0.08 in all bins 2 to 5 | **confirmed by sign**, significance was not required |

Both 10x lanes alone give the same picture, bystanders −0.027 and −0.039 and load 3 −0.137 and −0.133.

## What it means

The distal input penalty found in bulk HS68 reproduces independently in single cells of another fibroblast line with
another virus strain, and it **appears together with the virus in the cell**. Cells with only background viral RNA have
a penalty 3 to 4 times smaller than infected cells, and it jumps when the load goes above about 0.04. This is the first
argument for the direction virus in the cell gives the penalty, and not a property of the culture. The penalty saturates
already at a moderate load, loads 2 to 5 are the same, so it depends on the fact of active infection and does not grow in
proportion to the amount of viral RNA.

The small penalty in bystanders can have three reasons that these data can not tell apart. Some bystanders may be cells
at the very earliest stage of infection, since the cut by background RNA is rough. There may be paracrine signals from
infected neighbours. Or bystanders from later conditions are older in culture than the reference. Step 20 looked at
this again.

## Limitations

There is no real mock and the reference is the cells of the lowest load condition. Viral load coincides with time after
infection through the barcode conditions, and the barcode to time mapping was not used because GEO does not have it.
Landscape features are from HS68, the strain is different and the libraries are 3′. The unit of inference is a bin of
cells from one experiment and not independent replicates, and CIs over genes with HC3 do not include the uncertainty
over cells.
