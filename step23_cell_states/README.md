# Step 23. Predefined expression programs across cell states

Done on 6 December 2026.

## Why

This is the last unfinished item of the original plan (Project Roadmap, step 7: "Analyse HFF single-cell data with
Scanpy and AUCell to compare predefined expression programs across cell states and time points"). Steps 15, 18 and 20
built the cell state axis, but they always scored the same two quantities along it, the landscape size penalty and
the interferon score. **The programs themselves were never computed.** Irina also asked directly whether the
fibroblast identity program collapses and whether the cells move into a stem like state.

It was computed **locally**, on Irina's machine, because DANA was unavailable, in a venv with the standard stack. The
input is the step 18 tables, which are already on disk. The scripts are `scripts/130_programs.py` and
`scripts/131_fig.py`.

## Setup

The input is `step18_infection_stage/results/gene_responses_by_stage.tsv.gz`: for each of the 5 166 genes and each of
the 16 cell groups it holds `r_<group> = log2(group CPM / reference CPM)`. The groups are the bystanders plus 5 viral
load bins × 3 stage terciles (IE dominant "early", "mid", and late). The programs are Hallmark v7.0 (50 sets, 45 of
them with ≥ 15 genes in the analysis). The score of a program in a group is the **median response of its genes**, and
the load axis is obtained by averaging the three stage terciles inside a bin.

**Deviation from the plan:** AUCell and Scanpy were not used. AUCell ranks genes **within a cell** and gives a score
per cell; here the score is computed per group of cells from responses that are already aggregated. In substance this
answers the same question, but without a distribution over cells and without statistics over cells.

## Result 1. Identity programs fall, metabolic ones rise

All numbers are the median log2 response relative to the reference. For scale: **all genes together give +0.196 at
load 5** (normalising on host UMI raises the median overall, because viral RNA displaces host RNA unevenly).

| Program | Genes | Median elements | Bystanders | Load 1 | Load 3 | Load 5 |
|---|---|---|---|---|---|---|
| **Epithelial Mesenchymal Transition** | 134 | 7 | −0.045 | +0.044 | −0.522 | **−1.159** |
| **UV Response Dn** | 82 | 8 | −0.123 | −0.138 | −0.504 | **−0.451** |
| KRAS Signaling Up | 46 | 7 | +0.117 | +0.155 | −0.040 | −0.374 |
| **Angiogenesis** | 16 | 8 | +0.008 | +0.264 | −0.142 | −0.362 |
| Coagulation | 45 | 6 | +0.152 | +0.402 | −0.027 | −0.340 |
| Apical Junction | 77 | 5 | −0.226 | −0.224 | −0.254 | −0.322 |
| G2M Checkpoint | 119 | 4 | −0.331 | −0.527 | −0.283 | −0.271 |
| E2F Targets | 122 | 4 | −0.316 | −0.540 | −0.151 | −0.239 |
| … | | | | | | |
| Oxidative Phosphorylation | 118 | 3 | +0.099 | +0.129 | +0.422 | **+0.483** |
| Myc Targets V2 | 27 | 3 | −0.057 | −0.087 | +0.370 | +0.477 |
| Interferon α Response | 32 | 2 | **+2.008** | +2.091 | +0.883 | +0.505 |

**This is exactly the step 17 list, reproduced on other data and by another route.** There `Q4_vulnerable` was
enriched for UV Response Dn (FDR 1.9·10⁻¹²), EMT (2.2·10⁻¹¹), angiogenesis and migration, computed from the
residuals of a regression on bulk HS68. Here the same set falls out of directly scoring 45 programs in single cell
HFF, with no regression at all. Two independent routes lead to one list.

The interferon program behaves as it should and confirms step 20 from another side: **+2.0 in bystanders**, falling
to +0.5 at high load. HCMV silences interferon in the cell it has infected but does not stop the neighbours.

## Result 2. The main point: a program with a bigger landscape falls more

For each program we computed the median number of distal elements of its genes.

**Spearman(median number of elements, response at load 5) = −0.52 across the 45 programs.**

| Five programs with the biggest landscape | Elements | Response |
|---|---|---|
| Angiogenesis | 8 | −0.36 |
| UV Response Dn | 8 | −0.45 |
| Epithelial Mesenchymal Transition | 7 | −1.16 |
| Kras Signaling Up | 7 | −0.37 |
| **Tnfa Signaling via NF-κB** | **7** | **−0.07** |

| Five with the smallest | Elements | Response |
|---|---|---|
| Interferon α Response | 2 | +0.51 |
| Il6 Jak Stat3 | 3 | +0.16 |
| Pi3k Akt Mtor | 3 | +0.19 |
| Dna Repair | 3 | +0.15 |
| Myc Targets V2 | 3 | +0.48 |

This **carries the project's main result from the level of a gene to the level of a functional program**. Until now
the landscape size penalty was a coefficient in a regression over genes; here it is visible that it also organises
cell physiology. The programs that rest on many enhancers are the identity programs, and those are the ones that
fall.

The same table also contains an independent confirmation of step 17: **TNF-α/NF-κB has just as big a landscape
(7 elements) as EMT, but it does not fall at all (−0.07).** Step 17 found NF-κB to be the only resistant category at
a big landscape, and step 21 explained it by a self starting promoter. Here it can be seen directly: at the same
landscape size the fate of a program differs by a factor of 16.

## Result 3. Identity collapses early and keeps falling after the penalty saturates

The identity program (UV Response Dn + EMT + TGF-β + Angiogenesis, 240 genes) compared with the penalty across the
same 15 groups (`results/identity_vs_penalty.tsv`):

| Group | Identity | All genes | Identity over all genes | Penalty β ln(1+n) |
|---|---|---|---|---|
| load1_early | −0.088 | +0.038 | −0.126 | −0.053 |
| load2_early | −0.370 | −0.007 | **−0.364** | −0.146 |
| load3_mid | −0.474 | +0.222 | −0.696 | −0.133 |
| load4_late | −0.384 | +0.284 | −0.668 | −0.115 |
| load5_late | −0.710 | +0.099 | **−0.809** | −0.090 |

Two things stand out.

1. **Identity collapses at the same step as the penalty**, between bin 1 and bin 2, where the penalty jumps from
   −0.053 to −0.146. And like the penalty, it is already complete in **IE dominant** cells: at load 2 identity in the
   early cells is −0.370, while all genes sit at −0.007. Both therefore switch on before viral DNA replication
   (step 18).
2. **After that they part ways.** The penalty saturates and even weakens towards load 5 (−0.090), while identity
   keeps falling (−0.710). The Spearman between them across the 15 groups is only **+0.26**. They are not one
   phenomenon: the landscape penalty is an early stage mechanism, and something else is added to it later (direct
   repression, cell cycle arrest, exhaustion of the cell).

## Result 4. There is no stem like state, and these data cannot really test for one

Of the 16 canonical pluripotency and progenitor markers (POU5F1, NANOG, SOX2, LIN28A/B, KLF4, SALL4, DNMT3B, ZFP42,
TERT, MYC, TDGF1, DPPA4, PRDM14, UTF1, FOXD3), **exactly one is present in the analysis, MYC**, and it **falls**:
−0.57 → −1.61 → −1.38 along the load axis.

The other fifteen did not pass the ≥ 10 CPM threshold in the reference, because fibroblasts simply do not express
them. The honest wording is therefore: **there is no sign of a transition into a stem like state, but this dataset
cannot really test for one**, since the genes we would need are below the detection threshold.

The indirect programs say the same thing: E2F Targets −0.24 and G2M Checkpoint −0.27 (the cell is not dividing,
while stemness usually goes together with proliferation), and Myc Targets V1 near zero. The only exception is
Wnt/β-catenin at **+0.39**; with 42 genes and no correction I would not build anything on this, but I note it as a
lead.

The overall conclusion is the one I already gave for step 17: **the cell loses its own program, it does not acquire
another one.**

## Result 5. In bystanders identity does not drift

The identity program in bystanders is **−0.064** against −0.054 for all genes, so there is no difference. At the same
time bystanders do have a small landscape penalty (−0.033, step 15).

This is a useful discrepancy: **bystanders have the penalty but no collapse of identity.** Something weak and general
is at work in them (or an unnoticed early infection, step 20), while the collapse of the program requires a real
infection.

## Limitations

* **This is not AUCell.** The score is computed per group of cells from aggregated responses, not per cell. There is
  no distribution over cells, no confidence intervals and no test for a difference between groups. Every number in
  this step is descriptive.
* The Hallmark sets **overlap** with each other (EMT and UV Response Dn share genes), so 45 programs are not 45
  independent observations. The −0.52 correlation in result 2 is inflated by this.
* The load axis is the viral RNA fraction, **a proxy for progression and not for time**. A cell with a low load may
  be early in infection, or it may be supporting the infection poorly.
* The genes are limited to the 5 166 that have landscape features and at least 10 CPM in the reference. This bias
  against weakly expressed genes is exactly what makes the stemness test uninformative.
* The median number of elements per program ranges only from 2 to 8, so the scale is coarse and the rank correlation
  in result 2 rests on few levels.
* The landscape features were measured in HS68 while the cells are HFF (the general caveat of steps 15, 18 and 20).

## Files (`results/`)

| File | Contents |
|---|---|
| `programs_by_state.tsv` | 45 programs × 6 states plus the median landscape size of each program |
| `identity_vs_penalty.tsv` | the identity program against the penalty across the 15 groups |
| `report_programs.txt` | the full log |
| `fig9_programs_by_state.png` | figure 9 (panels A and B) |

## How to run

```bash
P=python     # locally: a venv with pandas, numpy, matplotlib
$P step23_cell_states/scripts/130_programs.py \
   step18_infection_stage/results _data_local/ext/h.all.v7.0.symbols.gmt \
   step18_infection_stage/results/penalty_by_stage.tsv step23_cell_states/results
$P step23_cell_states/scripts/131_fig.py \
   step23_cell_states/results/programs_by_state.tsv \
   step23_cell_states/results/identity_vs_penalty.tsv step23_cell_states/results
```
