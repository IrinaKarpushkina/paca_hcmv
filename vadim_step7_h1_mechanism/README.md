# Step 7 — what the H1 effect actually is: a landscape liability, not a failed buffer

Script: `scripts/27_h1_mechanism.py` (stages `core | dose | neigh | nhdf | why | final`).
Computed locally on the working copy; inputs are the cached tables of steps 1–6 and the NHDF
DESeq2/limma outputs of step 3. Statistics are implemented in numpy (OLS with HC3 standard errors,
gene bootstrap, rank tests) because this machine has no scipy/statsmodels.
Outcome throughout: `dRNA` = log2FC(HCMV/mock) of the gene; covariates: TEAD1 loss at the gene
(`dT_dist`, `dT_prom`), baseline expression, promoter CpG o/e, promoter ATAC and H3K27ac, gene
length and gene class. n = 6,426 genes with at least one distal HiChIP link.

## The answer in one paragraph

A gene's RNA loss scales with **how much distal enhancer input it has**, and not at all with
**which factor occupies that input**. The share of a gene's distal input coming from TEAD1
elements has no effect (+0.028 [−0.057; +0.112]), while the size of the landscape has a large one
(−0.225 [−0.268; −0.183] per log element, i.e. −0.035 log2 per element). The `smallTEAD1_manyAlt`
group simply has a bigger total landscape (median 4 vs 2 elements), which is why it falls more.
A large alternative landscape is therefore not a reserve that fails to buffer; it is a liability.

## Results

### 1. The predictor is landscape size, not composition
| model term | β [95 % CI] |
|---|---|
| log(1 + n distal elements) | **−0.225 [−0.268; −0.183]** |
| n distal elements (linear) | −0.035 [−0.041; −0.029] |
| log(1 + total HiChIP contact) | **−0.159 [−0.182; −0.135]** |
| TEAD1 share of distal input | +0.028 [−0.057; +0.112] (n.s.) |
| activity of non-TEAD1 landscape (`lA_N`) | −0.047 [−0.065; −0.030] |
| activity of TEAD1 landscape (`lA_T`) | −0.060 [−0.079; −0.040] |

TEAD1 and non-TEAD1 input carry the *same* per-unit penalty. Adding `has TEAD1` as an interaction
changes nothing (−0.082 [−0.322; +0.158]). Linear in the number of elements fits marginally better
than logarithmic (R² 0.188 vs 0.181), i.e. the losses add up rather than saturate.

### 2. Dose–response
Deciles of total distal contact (median number of elements in brackets):

| decile | 1 (1 elem) | 4 (4) | 7 (7) | 9 (8) | 10 (13) |
|---|---|---|---|---|---|
| median ΔRNA | +0.08 | −0.03 | −0.15 | −0.38 | **−0.90** |
| share of genes going down | 0.45 | 0.52 | 0.59 | 0.68 | **0.82** |

Top vs bottom decile: −0.98 log2 (p < 1e-300).

### 3. It is a loss of drive, not a larger dynamic range
| gene set | β of total contact |
|---|---|
| repressed genes (ΔRNA < −0.5) | −0.094 [−0.130; −0.058] |
| induced genes (ΔRNA > +0.5) | −0.016 [−0.036; +0.004] (n.s.) |

Genes induced by the infection are induced just as much whether they have 1 or 13 distal elements.
A uniform ceiling on transcription would have damped induction too; a loss of the *pre-existing*
enhancer input would not. The latter is what we see.

### 4. What does **not** explain it
| candidate | result |
|---|---|
| activity loss of the gene's own elements (ABC-weighted) | +0.107 [+0.058; +0.157] — wrong sign; the penalty is unchanged (−0.230) |
| sequence composition and motifs of its elements (GC, E-box, AP-1) | penalty unchanged (−0.234) |
| promoter class (interactions with CpG o/e, promoter H3K27ac, expression) | all n.s.; effect present in every CpG and expression quartile, strongest in the highest |
| gene architecture (length, exons) | in the model throughout |
| loop retention in HCMV | `log_cc_ratio` +0.064 [+0.045; +0.083] — ten times smaller than the liability itself |
| genomic neighbourhood / domain-level shutdown | ρ(ΔRNA, neighbours' ΔRNA) = +0.08 (±1 Mb); penalty survives at −0.211; residual autocorrelation ρ = +0.04 |
| the mesenchymal/EMT gene class | −0.157 outside the class vs −0.189 inside it |
| library composition / normalisation | identical with rank-normalised NHDF outcomes |

### 5. What does modulate it
* The per-element penalty is **larger where the elements lose more activity** (interaction
  log n × mean ΔactivIty +0.288 [+0.183; +0.394]) and **where the element set is AT-rich**
  (interaction with mean GC +1.069 [+0.241; +1.896]). Weak, low-CpG enhancers are the ones that
  fail; GC/CpG-rich elements hold (step 4).
* Expression above what the promoter alone predicts (the enhancer-driven excess) predicts the drop
  on its own: −0.518 [−0.670; −0.365]; landscape size survives next to it (−0.152).
* Elements counted by a ±100 kb window predict as well as HiChIP-linked ones (−0.212), and the two
  are partly independent (−0.165 and −0.163 together): the liability is the gene's enhancer
  dependence, not one particular loop call.

### 6. Reproduced in NHDF, and already in newly made RNA
HS68 features, NHDF outcome (Rosencrance & Walsh), same model:

| outcome | β of log(1 + n elements) |
|---|---|
| HS68 48 h | −0.225 [−0.268; −0.183] |
| NHDF TT-seq 72 h | −0.193 [−0.233; −0.154] |
| NHDF TT-seq 96 h | −0.159 [−0.201; −0.116] |
| NHDF total RNA 72 h | −0.144 [−0.186; −0.102] |
| NHDF total RNA 96 h | −0.127 [−0.171; −0.082] |

The penalty is **larger in TT-seq than in total RNA** (D = TT − total: −0.053 and −0.056), so it
originates at synthesis and the already-made RNA pool partly buffers it.

## Mechanism

1. HCMV degrades the productivity of distal enhancer input roughly uniformly: H3K27ac falls on
   almost every distal element (median ≈ −1), accessibility shifts from distal elements to
   promoters (step 8: ATAC distal −0.58, promoters +0.36…+0.44 log2), and loops are largely retained.
   Elements stay in contact but deliver less. (Corrected 19.10.2026: an earlier version said
   accessibility at non-TEAD1 elements barely changes.)
   Loss of TEAD1 is one instance of this, not its cause.
2. Each distal input a gene depends on therefore turns into a loss, and the losses add
   (−0.035 log2 per element; −0.98 log2 between the extreme deciles).
3. Promoter-proximal and newly built drive is spared, which is why induction is not damped.
4. The weakest (AT-rich, low-CpG) elements fail first and carry the largest per-element penalty —
   the pattern expected if a limited pool of enhancer-delivered activation is being competed for.

So: genes with a large TEAD1-free landscape fall harder than TEAD1-dominated genes **because they
are more enhancer-dependent overall, and the infection taxes every enhancer**. Within the small
TEAD1 tercile the TEAD1-only genes are the ones with little distal input of any kind, so they have
little to lose.

## What this does not establish

* The physical cause of the lost productivity (coactivator/Pol II diversion to viral replication
  compartments vs. a chromatin change not captured by H3K27ac/ATAC) is not measured here. Direct
  tests: p300/BRD4/Pol II occupancy in infected fibroblasts, or spike-in-normalised H3K27ac.
* Element-level changes are the authors' DiffBind LFCs on host-normalised signal; the global
  H3K27ac drop is still subject to the normalisation audit (variant 3 of the open question).
* HiChIP contacts and elements are measured in HS68 only; the NHDF transfer is an association with
  external features, not a re-measurement.

## Files

| file | content |
|---|---|
| `results/report_core.txt`, `report_dose.txt`, `report_neigh.txt`, `report_nhdf.txt`, `report_why.txt`, `report_final.txt` | full logs of the six stages |
| `results/genes_final.tsv.gz` | gene table with landscape, element-aggregate, neighbourhood and NHDF columns |
| `results/landscape_penalty_by_dataset.tsv`, `dRNA_by_contact_decile.tsv` | numbers behind the figure |
| `results/fig_step27_landscape_liability.png` | A dose–response, B size vs composition, C transfer to NHDF |
