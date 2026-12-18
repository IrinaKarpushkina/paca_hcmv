# Step 21. Resistance is written in the promoter

Done on 5 December 2026.

## Question (plan item 4.1, also A3 of Vadim's plan for step 16)

The main result of the project is the penalty for the size of the distal landscape: the more distal elements a gene
has, the more it falls during infection. But the penalty is an average. Are there genes that do not depend on their
enhancers, and if so, can this be read off their promoter? The candidates from the literature are GABPA and YY1,
factors of housekeeping promoters that start transcription without help from distal elements.

**The trap is GC.** GABPA, YY1, NRF1 and SP1 sit in GC rich promoters with CpG islands, and GC on its own predicts
the response (step 16, A2c). Promoter GC and CpG o/e are therefore mandatory covariates, and what interests us is
not the main effect of a motif but the **motif × ln(1+n) interaction**: does the motif weaken the penalty?

Promoters (TSS−900…+300, hg19, strand aware) were read from `hg19.2bit` and scanned with JASPAR matrices (log odds,
a hit is ≥ 85 % of the matrix maximum, both strands). Eight motifs were tested: GABPA, YY1, NRF1, SP1, NFYA, ELK1,
TEAD1, CTCF. The script is `scripts/110_motifs.py`.

## Result 1. Two independent promoter signals weaken the penalty

The motif × ln(1+n) interaction, where a positive value means that a gene with the motif loses less per element.
The model also contains promoter GC and CpG o/e, logTPM, length, promoter ATAC and H3K27ac, distal and promoter
ΔTEAD1, and the TEAD1 share from ABC.

| Motif | HS68, 48 h | NHDF TT-seq, 72 h | NHDF total, 72 h |
|---|---|---|---|
| **GABPA** | **+0.255** [+0.143; +0.366] | **+0.288** [+0.177; +0.398] | **+0.250** [+0.136; +0.363] |
| **NRF1** | **+0.220** [+0.127; +0.314] | **+0.200** [+0.105; +0.296] | **+0.214** [+0.116; +0.312] |
| ELK1 | +0.212 [+0.068; +0.357] | +0.247 [+0.094; +0.401] | +0.251 [+0.119; +0.382] |
| YY1 | +0.047 [−0.090; +0.183] | +0.165 [+0.034; +0.296] | +0.109 [−0.008; +0.227] |
| SP1 | −0.038 | −0.031 | −0.045 |
| NFYA | −0.070 | −0.165 | −0.128 |
| TEAD1, CTCF | unstable (little variation) | | |

GABPA, NRF1 and ELK1 pass Bonferroni correction for 8 motifs in all three responses. YY1, the original candidate from
the plan, does not pass on the motif, and in HS68 it shows no effect at all, but it does pass **on real binding**, see
result 3: it was not YY1 that failed, it was the way of looking for it.

ELK1 and GABPA are both ETS factors and their motifs overlap strongly (correlation of calls 0.54). In a joint model
ELK1 is absorbed completely by GABPA (+0.05 [−0.12; +0.23]), while NRF1 is independent (correlation with GABPA 0.02)
and holds on its own. So there are **two signals, not three**: an ETS promoter and an NRF1 promoter.

## Result 2. The effect is dose dependent: with two factors the penalty disappears

β for ln(1+n) by the number of these promoter factors (GABPA, NRF1, ELK1):

| Factors in the promoter | HS68, 48 h | NHDF TT-seq, 72 h | Genes |
|---|---|---|---|
| none | −0.279 [−0.329; −0.230] | −0.273 [−0.323; −0.222] | 5 065 |
| one | −0.144 [−0.230; −0.058] | −0.090 [−0.180; +0.000] | 1 056 |
| two | **+0.043** [−0.105; +0.190] | **+0.095** [−0.071; +0.261] | 275 |
| three | — | — | 30 (too few) |

The penalty falls step by step, and in genes with two factors it is **indistinguishable from zero**. Such a gene
responds to infection in the same way no matter how many distal elements it has.

## Controls

* **It is not GC.** A direct test: the ln(1+n) × promoter GC interaction is −0.004 [−0.046; +0.037] (HS68) and
  −0.013 [−0.055; +0.028] (NHDF TT-seq). GC on its own does not change the penalty; the motifs do.
* **It is not "housekeeping gene" under another name.** Adding the gene class and **its own interaction** with
  ln(1+n) leaves the motifs in place: GABPA +0.204 [+0.093; +0.315] and NRF1 +0.185 [+0.091; +0.279] in HS68, and
  +0.250 and +0.176 in NHDF. The interaction with class is itself unstable and flips sign between responses
  (−0.203 and +0.236), so it is noisy on its own.
* **It is not "they simply have fewer enhancers".** The median number of elements is 3 for genes with a motif and 4
  for genes without one. The difference is real, but it is accounted for: the quantity of interest is the slope along
  ln(1+n) inside a group, not the mean of the group.
* **Reproducibility.** Three independent measurements of the response (HS68 total, NHDF TT-seq, NHDF total), in
  different cells and at different times, agree in sign and in order of magnitude.

## Result 3. With real binding (ChIP) the effect is stronger, and YY1 does work after all

A motif is not binding, so plan item 4.2 was carried out: the same test on real ChIP peaks.

**First an honest limitation.** ChIP-Atlas (hg19) contains **no experiment at all** for GABPA, NRF1, YY1, TWIST1,
TCF4 or PRRX1 **in fibroblasts**. The fibroblast test as written in the plan cannot be run on anything. GABPA, NRF1
and YY1, however, bind CpG island promoters in almost any cell type, so their peaks from other lines are an
imperfect but workable substitute: they show that a given promoter is **of the kind that such a factor binds**. That
reasoning **does not transfer** to TWIST1, TCF4 and PRRX1: those are identity factors, their binding is cell type
dependent by definition, and nothing is claimed about them here.

12 experiments per factor were used (ChIP-Atlas, threshold 0.05), and a promoter counts as bound when a peak is
present in at least half of the experiments.

| Factor | Bound promoters | Interaction, HS68 | NHDF TT-seq 72 h | NHDF total 72 h |
|---|---|---|---|---|
| GABPA | 36 % | **+0.281** [+0.210; +0.352] | **+0.297** [+0.226; +0.369] | +0.244 [+0.173; +0.316] |
| NRF1 | 41 % | **+0.207** [+0.134; +0.279] | **+0.216** [+0.142; +0.290] | +0.190 [+0.117; +0.263] |
| YY1 | 64 % | **+0.223** [+0.141; +0.304] | **+0.231** [+0.149; +0.313] | +0.196 [+0.114; +0.279] |

Three things are worth noting.

1. **Binding beats the motif.** With both the motif and the ChIP call in one model, ChIP takes the whole effect: for
   GABPA the motif gives +0.082 [−0.035; +0.198] against ChIP +0.267 [+0.192; +0.342], and for NRF1 +0.086 against
   +0.182. The motif was therefore only a noisy proxy for binding, which is exactly what you expect if the effect is
   real.
2. **YY1 is rehabilitated.** It did not work on the motif but it works on binding (+0.22). The motif call seems to be
   what failed: 98 % of the promoters that carry a YY1 motif are bound, but the motif is found in only a small
   fraction of the bound promoters. The plan's original hypothesis about YY1 was right; what failed was the way of
   testing it.
3. **Power went up threefold.** There are 2 300 to 4 100 bound promoters against 450 to 900 with a motif.

The dose dependence by the number of factors that actually bind (GABPA and NRF1):

| Factors bound | HS68, 48 h | NHDF TT-seq, 72 h | Genes |
|---|---|---|---|
| none | −0.304 [−0.377; −0.230] | −0.315 [−0.389; −0.241] | ≈ 2 790 |
| one | −0.146 [−0.202; −0.089] | −0.092 [−0.153; −0.031] | ≈ 2 310 |
| both | −0.087 [−0.154; −0.021] | **−0.027** [−0.096; +0.042] | ≈ 1 320 |

## What it means

A gene's resistance to infection is partly **written in its promoter**. A gene with an ETS or an NRF1 promoter can
start on its own and needs no delivery from distal elements; losing enhancers, it loses almost nothing. A gene
without such motifs rests on its distal elements, and the more of them it has, the more it has to lose.

This is a direct extension of the project's main claim, that the alternative landscape is not a reserve but an
obligation. The obligation does not arise for every gene: it arises for genes whose promoters are weak starters on
their own. It agrees with step 17, where the resistant genes are mostly genes of basic metabolism and the vulnerable
ones are genes of cell identity; that observation now has a mechanism that can be read straight from the promoter
sequence.

It also refines the picture from the paper. Sayeed et al. explain the drop by the loss of TEAD1 on enhancers. Our
result says that the outcome is decided not only by what happens to the enhancer, but also by **whether the promoter
needs an enhancer at all**.

## Caveats

* The hit threshold, 85 % of the matrix maximum, is arbitrary. With a softer threshold the "with motif" groups would
  grow and the effect would most likely weaken; several thresholds were not tested.
* A motif is not binding. Direct confirmation needs GABPA and NRF1 ChIP in fibroblasts (plan item 4.2, by the same
  logic).
* The "two factors" group is small (275 genes) and its interval is wide. The claim that the penalty disappears means
  that it is indistinguishable from zero at this power, not that it is proven to be zero.
* The promoters and the landscape features come from HS68 (hg19); the NHDF responses are transferred gene by gene,
  as in step 13.
* Motifs are searched in a fixed window around the annotated TSS, and genes with several promoters are annotated by
  the main one.

## Files (`results/`)

| File | Contents |
|---|---|
| `genes_motifs.tsv.gz` | genes with their motif calls and best scores |
| `motif_interactions.tsv` | all motif × ln(1+n) interactions across the three responses |
| `genes_motifs_chip.tsv.gz` | the same plus binding from ChIP-Atlas |
| `chip_interactions.tsv` | binding × ln(1+n) interactions |
| `report_motifs.txt`, `report_chip.txt` | the full logs |
| `fig_promoter_escape.png` | figure 4a,b of the report |

## How to run

```bash
P=python   # hcmv environment from environment.yml, run from the repository root
$P step21_promoter_motifs/scripts/110_motifs.py \
   step13_flexible_models/inputs/genes.tsv.gz \
   _data_local/bw/hg19.2bit _data_local/ext/jaspar \
   step21_promoter_motifs/results
```

The JASPAR matrices are downloaded once:

```bash
cd _data_local/ext/jaspar
for M in MA0062.2 MA0095.2 MA0506.1 MA0079.5 MA0060.3 MA0090.3 MA0028.2 MA0139.1; do
  curl -sS -o $M.jaspar "https://jaspar.elixir.no/api/v1/matrix/$M.jaspar"
done
```

Result 3 comes from `scripts/111_chip.py`, run after `110_motifs.py` on the table it writes; its usage is
`python 111_chip.py <genes_motifs.tsv.gz> <peaks_dir> <out_dir>`, where `<peaks_dir>` holds the ChIP-Atlas peak files
named `<FACTOR>_*.bed`. The figure is made by `scripts/112_fig_promoter.py`, registered as the pixi task `fig4ab`; it
needs no arguments and reads `results/` directly.

---

## Appendix: plan item 4.2 (ChIP for TWIST1/TCF4) closed negatively

The plan intended to confirm the TEAD1 → TWIST1/TCF4/PRRX1 cascade with public ChIP in fibroblasts. A check of
ChIP-Atlas (hg19, the full `experimentList`) shows that there are **no TWIST1, TCF4 or PRRX1 experiments in
fibroblasts at all**. Only distant cell types are available: TWIST1 in ESC derived neural crest and in 293, TCF4 in
ESC derivatives and neuroblastoma, PRRX1 in breast cancer lines. They cannot be transferred to fibroblasts, because
these are cell identity factors whose sites change together with the cell type, and that is exactly why such a test
would have been meaningless.

What was done from item 4.2: the same motif to binding logic was applied to the promoter factors (result 3), where
transfer between cell types is justified. The cascade downstream of TEAD1 stays at the level of motifs, as it was in
step 5.
