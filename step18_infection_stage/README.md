# Step 18. The landscape size penalty appears before viral DNA replication

Done on 5 December 2026.

## Question

Step 16 (§ 5, item 4) calls two mechanisms indistinguishable: (a) **viral proteins** rewire host regulation,
and (b) the **amplified viral genome** acts as a sink for coactivators. Single cell data can separate them:
**the late (γ) genes of HCMV are expressed only after viral DNA replication**, while the immediate early (IE)
genes are expressed before it. The late / IE ratio inside a cell therefore shows how far the infection has
gone, **independently of how much viral RNA** the cell contains in total.

* If the penalty is already present, and no weaker, in cells where IE genes dominate, then its cause is the
  early events and the viral proteins, not the accumulated genome.
* If the penalty appears only together with the late genes, replication is to blame.

Data is GEO GSM5029518 (Hein and Weissman 2021; HFF, HCMV Merlin, 10x 3′ v2), the same as in step 15.
It was computed on DANA: QC as job 459658 (`cscc-cpu-p`, 4 CPU, 64 GB), everything else on the login node in
the environment `/nfs-stor/irina.karpushkina/sw/conda/envs/hcmv`. The script is `scripts/80_stage.py`.

## Setup

* QC and the definitions of the reference, the bystanders and the 5 viral load bins are **exactly as in
  step 15** (11 771 cells out of 14 514; the reference is the condition with the lowest load; the response is
  log2(bin CPM / reference CPM) on host UMI).
* Markers of the kinetic classes, by the canonical UL names in the Merlin annotation:
  * **IE:** UL123 (IE1), UL122 (IE2), US3;
  * **E:** UL54, UL57, UL112, UL105, UL84, UL37, UL38;
  * **L:** UL99 (pp28), UL32 (pp150), UL94, UL86 (MCP), UL80, UL75 (gH), UL55 (gB), UL115 (gL), UL100.
* Two ways of splitting the cells, both of them terciles **inside each load bin**, so that the total viral
  fraction is matched: (1) `stage` = log2[(L + 1)/(IE + 1)]; (2) `ie_frac` = the share of IE UMI among viral UMI.
* For each of the 16 cell groups (the bystanders plus 5 load bins x 3 stage terciles) we fit model 2 of step 15 (OLS, HC3); the quantity of interest is β for ln(1+n).

## Results

### 1. At equal viral load the penalty is stronger where more IE genes are expressed

| Load bin | Viral fraction | β ln(1+n), IE dominant (early) | β, late | Difference |
|---|---|---|---|---|
| 1 | 0.016 | **−0.053** [−0.078; −0.028] | −0.019 [−0.048; +0.010] | +0.034 [−0.004; +0.073] |
| 2 | 0.038 | **−0.146** [−0.173; −0.119] | −0.084 [−0.111; −0.057] | **+0.062** [+0.024; +0.100] |
| 3 | 0.069 | **−0.169** [−0.200; −0.137] | −0.114 [−0.145; −0.084] | **+0.055** [+0.011; +0.098] |
| 4 | 0.129 | −0.147 [−0.180; −0.114] | −0.115 [−0.148; −0.082] | +0.032 [−0.015; +0.079] |
| 5 | 0.368 | −0.118 [−0.154; −0.083] | −0.090 [−0.133; −0.048] | +0.028 [−0.028; +0.084] |

The second split, directly on the IE fraction, mirrors this: at a high IE fraction the penalty is stronger by
0.028 to 0.055 log2 in all five bins, significantly so in bins 2 and 3.

### 2. What it means

* **The penalty is already fully present in cells where the IE program dominates**; in bin 2 it is even at its
  strongest there, −0.146 against −0.084. The "accumulated viral genome as a coactivator sink" version predicted
  the opposite: the penalty should have been weak before replication and should have grown with the late phase.
  It does not.
* The direction of the effect points to the **early events of infection**: the IE1 and IE2 proteins (IE2 is known
  to bind p300/CBP and TBP) or the immediate response of the cell, rather than the amount of viral DNA.
* Together with step 15, where the penalty appears when the virus appears in the cell and then saturates, the
  picture is this: **the penalty is a switch that turns on at the start of infection and afterwards depends
  neither on the amount of viral RNA nor on whether replication has happened.**

## Caveats

* The late / IE ratio is an indirect marker of stage, and in a snapshot of a single experiment it is confounded
  with time since infection: a cell with a high IE share can be either an early infected cell or a cell whose late
  program never started. This is not critical for our conclusion, because what matters is that the penalty is
  **already there**.
* The differences (0.03 to 0.06 log2) are smaller than the penalty itself (0.08 to 0.17), so the penalty is
  expressed in both groups. This argues against "replication only", but it does not prove "viral proteins only".
* The confidence intervals of the differences are approximate: the groups are computed on the same genes, so the
  responses are correlated.
* There are few markers, 3 IE and 9 L, and 3′ libraries together with the overlapping HCMV transcripts make exact
  assignment hard. In bin 1 the median IE UMI count is 1, so the estimates there are especially noisy.
* There is no real mock in the data (see step 15), and the landscape features were measured in HS68, not in HFF.
* A direct test of the mechanism needs an experiment with a replication inhibitor (ganciclovir, foscarnet) or with
  an IE2 mutant. The stages would then be separated by design rather than by markers.

## Files (`results/`)

| File | Contents |
|---|---|
| `cells_qc.tsv.gz`, `genes.tsv.gz`, `matrix_genes_x_cells.npz` | QC output, written by the step 15 script |
| `penalty_by_stage.tsv`, `penalty_by_ie_frac.tsv` | β for the size of the distal input across the 16 cell groups |
| `cells_stage.tsv.gz`, `cells_ie_frac.tsv.gz` | cells with their load and stage classes |
| `gene_responses_by_*.tsv.gz` | gene responses per group |
| `report_stage.txt`, `report_ie_frac.txt` | logs |

## How to run

```bash
P=python   # hcmv environment from environment.yml, run from the repository root
R=step18_infection_stage/results
$P step15_single_cell/scripts/60_load_qc.py _data_local/geo/GSE165291/processed $R   # via sbatch, 64 GB
$P step18_infection_stage/scripts/80_stage.py $R step15_single_cell/inputs/predefined_gene_sets.tsv $R stage
$P step18_infection_stage/scripts/80_stage.py $R step15_single_cell/inputs/predefined_gene_sets.tsv $R ie_frac
```
