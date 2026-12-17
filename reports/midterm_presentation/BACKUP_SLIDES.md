# Backup slides (after Conclusion) — alternative explanations

## B1. Alternative explanations we tested
Figure: `figures/B1_robustness.png` (forest plot: H1 contrast and Model 2 slope under each adjustment).

| Alternative explanation | Test | Result |
|---|---|---|
| Functional gene class (EMT, adhesion, NF-κB) | adjust for class | −0.29 → −0.26, survives |
| Linear proximity, not contact | ±100 kb window instead of HiChIP loops | no effect without contact (p = 0.6) |
| Their alternative elements degrade more | adjust for ΔA of non-TEAD1 elements | unchanged; their elements fall *less* (−0.22 vs −0.48) |
| Hidden sub-threshold TEAD1 | TEAD1 signal adjusted for GC | explained by GC content |
| Elements just echo transcription | element → own-gene RNA slope | ≈ 0.02, not supported |
| Second program (TWIST / E-box) | E-box input share → ΔRNA | wrong sign (+0.58), rejected |
| Promoter, gene length, CpG, loop retention | all together | not removed (−0.23 → −0.30) |
| Expression level / LFC shrinkage | + baseMean; by quartile; NHDF unshrunk LFC | −0.25 → −0.25; strongest in top quartile (−0.26); MLE = shrunk |
| Chance | stratified permutation (2,000) | null 95 % [−0.13; +0.13]; observed −0.25, p < 0.001 |
| Super-enhancer collapse | ROSE-style stitched clusters | SE adds nothing (+0.04, n.s.) |
| Competition for shared hubs | private vs shared elements | private −0.23, shared −0.06 |
| Specific to HS68 | transfer to NHDF | −0.16 … −0.24, transfers |
| Post-transcriptional only | TT-seq vs total, 72 h | TT = total: already at synthesis |

Speaker line: "We tried to kill the effect with every simpler explanation we could think of; none removes it."

## B2. How we parametrised the landscape
| Landscape measure | Effect on ΔRNA | Reading |
|---|---|---|
| Number of distal elements, log(1+n) | −0.22 | reference (Model 2) |
| Number, linear | −0.035 per element | losses add, no saturation |
| Total HiChIP contact | −0.16 (R² 0.189 vs 0.181) | same axis as count (ρ = 0.85) |
| Count + contact + distance | contact −0.22, distance −0.14 | at equal contact, distant input is worse |
| TEAD1 share of input | +0.03, n.s. | composition does not matter |
| TEAD1 vs non-TEAD1 counts | −0.17 vs −0.10 (difference n.s.) | both penalise |
| Strongest element (at equal count) | +0.47 | a strong lead element protects |
| Independent clusters vs elements per cluster | −0.27 vs −0.03 (n.s.) | separate inputs count, not density |
| Super-enhancer-like cluster | +0.04, n.s. | no SE-specific vulnerability |
| Private vs shared elements | −0.23 vs −0.06 | gene-specific inputs carry the penalty |

Take-home: the penalty scales with the amount of independent, gene-specific distal input — not with its
composition, not with super-enhancer status.

## B3 (optional). "Genes without TEAD1 don't fall" vs "they also pay for landscape size"
On average genes without TEAD1 elements do not fall (median ΔRNA +0.03, n = 731; TEAD1-linked genes −0.14), but within them a larger
landscape still gives a larger drop (−0.075, p = 0.03): their landscapes are small (median 1 element).
