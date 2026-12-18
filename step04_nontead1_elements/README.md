# Step 4. Why elements without TEAD1 go down, H1.8

Vadim Gvozdev, 18 October 2026. Continues steps 1 to 3, scripts 23 and 24. Data is HS68 at 48 h on the element level.

## Question

In H1.2 it turned out that active distal elements without a TEAD1 peak do not stay stable during infection, they
lose activity together with the RNA of the gene. If they are not a reserve but a target of infection themselves,
this hints at a second way the virus acts. We tested three versions.

| Version | Idea | Prediction |
|---|---|---|
| V1 second hit | infection independently switches off another factor | falling elements are enriched for a non TEAD motif, and the drop does not depend on TEAD1 loss nearby |
| V2 hidden TEAD or hub decay | no peak does not mean no TEAD, there may be subthreshold TEAD1 or the whole hub decays | the more subthreshold TEAD1 and the stronger TEAD1 loss in the hub and around, the stronger the drop |
| V3 echo | H3K27ac just follows the drop of transcription | element change follows the gene RNA the same way whether there is TEAD1 in the hub or not |

## Data and approach

We take the 44 012 active distal elements of step 1, 18 662 of them without a TEAD1 peak. Changes are the authors
DiffBind LFC, ATAC from supp2 sheet HFF, H3K27ac and TEAD1 from supp8, and activity change is
`dAct = ½(dATAC + dK27)`. Element to gene links by HiChIP loops, ΔRNA and the TEAD1 loss of the gene `dT_dist` come
from step 2, and baseline TEAD1, CTCF, ATAC and H3K27ac signals in uninfected cells from step 1. Sequences are hg19
from the UCSC 2bit, and for every element we computed GC and CpG o/e. Motifs are known HOMER motifs from
`findMotifs.pl` in windows of ±150 bp around the element centre. Falling elements are the lowest quartile of `dAct`
and stable ones the top quartile, the sets are matched by GC in 0.02 bins and elements with a CTCF peak are left out.

## Results

### General picture

H3K27ac drops almost everywhere, the median over all elements is −1.1, so all conclusions are relative. Elements
without TEAD1 lose H3K27ac, −0.77, while ATAC barely changes, −0.04. Elements with TEAD1 lose both, ATAC −0.61 and
H3K27ac −1.29.

### The main covariate is GC content

The change of an element is tied to its GC content more than to anything else, Spearman 0.60. AT rich elements fall
and GC and CpG rich ones are stable. This shows up in all three assays, ATAC, H3K27ac and TEAD1 ChIP, and also for
TEAD1 elements, 0.29 to 0.38. It can be biology, AT rich enhancers go off while CpG rich elements hold, or it can be
a technical GC shift between infected and control libraries. With only the authors LFC and no raw reads we can not
tell these apart. That is why every test below was repeated with a GC and CpG correction or on GC matched sets.

### V2, hidden TEAD1 is not supported, but hub decay and neighbourhood are partly supported

Without correction, the higher the TEAD1 signal of a no peak element, the stronger the drop, from +0.09 to −0.91 over
deciles with β = −0.31, and the CTCF control has the opposite sign. But TEAD1 signal is higher in AT rich elements,
ρ = −0.41 with GC. After correcting for GC and CpG β = −0.003 with p = 0.64, and inside GC quintiles only a weak
link stays, ρ from −0.10 to −0.25. So this effect is mostly explained by sequence composition.

The neighbourhood effect survives the GC correction. The slope of element drop on the TEAD1 loss of the nearest TEAD1
element is 0.22 within 5 kb, 0.09 at 5 to 20 kb and 0.03 to 0.04 further than 20 kb. So TEAD1 loss does spread
locally to neighbours. The HiChIP hub also matters after GC correction, TEAD1 loss in the hub predicts the drop of a
linked element without TEAD1 with β = 0.13 [0.10; 0.15] and p = 2e-20.

### V3, the transcription echo is not supported

After correcting for GC and the hub, the link of an element to the RNA of its own gene is almost zero, 0.016. In
hubs without TEAD1, 427 elements, there is no slope at all, −0.03 [−0.10; +0.04].

### V1, the second hit is supported

The strictest set has elements without hidden TEAD1, below the median signal, and far from TEAD1 losses, more than
20 kb away or with only weak loss nearby. GC is matched, 340 falling against 340 stable.

| Motif | Falling | Stable | q |
|---|---|---|---|
| TWIST, E-box bHLH | 8.2 % | 0.7 % | 3e-4 |
| TCF4, E-box | 46.5 % | 31.8 % | 0.01 |
| C/EBP | 16.5 % | 8.6 % | 0.09 |
| TEAD | 11.8 % | 7.4 % | 0.69, n.s. |
| AP-1, FRA1 | 25.3 % | 47.3 % | 3e-4, in the **stable** set |

Over all elements without TEAD1, 1 603 against 1 603 with GC matched, the picture is the same, E-box bHLH and C/EBP in
the falling set with q < 1e-10. The TEAD motif is moderately enriched, 16.5 % against 11.1 % with q = 3e-4, which fits
the local part of V2.

The expression of the matching factors drops during infection in both models, also in newly made RNA in TT-seq:

| Factor | HS68 48 h | NHDF total 96 h | NHDF TT 96 h |
|---|---|---|---|
| TWIST2 | −2.8 | −2.6 | −2.6 |
| TWIST1 | −0.7 | −1.5 | −2.0 |
| TCF4 | −2.4 | −1.3 | −0.8 |
| PRRX1 | −2.2 | −2.2 | −1.8 |
| CEBPD | −2.2 | −3.5 | −2.6 |
| ATF3, AP-1 | +3.0 | +2.0 | 0.0 |

Other AP-1 factors like FOS, FOSL1 and JUNB rather go down in NHDF, so the stability of AP-1 elements is not
explained by simple AP-1 induction.

### A separate observation

For genes with the H1 effect, `smallTEAD1_manyAlt`, the elements without TEAD1 fall **less** than for other TEAD1
genes, −0.22 against −0.48, and ATAC even goes up by +0.19. So the stronger RNA drop of these genes is not explained
by decay of their alternative elements. This agrees with step 2, where correcting for ΔA_nonTEAD1 almost did not
change the effect, and it stays an open question here.

## Conclusion

The drop of elements without TEAD1 is made of at least two parts. One is local spreading of TEAD1 loss to neighbour
elements and to elements of the same HiChIP hub, the same mechanism just wider than the peaks. The other is a TEAD
independent loss of an enhancer program with TWIST and E-box bHLH motifs and partly C/EBP. TWIST1, TWIST2, TCF4, PRRX1
and CEBPD themselves fall during infection in both models. This is a candidate for the second hit, switching off the
mesenchymal EMT program of fibroblasts, which fits the strong drop of the EMT set in fgsea. Enhancers with AP-1 stay
stable. The transcription echo is not supported, and the hidden subthreshold TEAD1 is mostly explained by GC content.

## Limitations

LFCs come from the authors DiffBind and there are no ChIP replicates in GEO, so the GC dependence may be partly
technical. A motif is not binding. bHLH E-box motifs look alike across families, so TWIST here means the E-box class
and not proven TWIST, and the strict set has only 340 plus 340 elements. TEAD independence is not proven either,
TWIST and PRRX1 in fibroblasts may depend on YAP and TAZ themselves. This needs a check by TWIST1 binding in public
fibroblast ChIP-seq, and later we found that such data does not exist in ChIP-Atlas. The open question about the H1
genes needs its own analysis.

## How to run

```bash
python step04_nontead1_elements/scripts/23_nontead1_elements.py
HOMER_BIN=<homer>/bin GENOME_2BIT=_data_local/bw/hg19.2bit SUPP11=step00_paper_reproduction/data/elife-101578-supp11.xlsx \
  python step04_nontead1_elements/scripts/24_gc_and_motifs.py
```

Script 24 uses the output of script 23 and the DESeq2 tables of step 3. It needs HOMER v5.1 installed with
`configureHomer.pl` and `twoBitToFa` in PATH. Software versions we used are in `docs/environments/`.

## Files in `results/`

| File | What |
|---|---|
| `report.txt`, `report_step24.txt` | full logs of scripts 23 and 24 |
| `A_element_categories.tsv` | element changes by context |
| `BC_element_models.tsv`, `V3_echo_slopes.tsv`, `V2_*.tsv` | models of script 23 without GC correction |
| `gc_adjusted_tests.tsv` | all V2 and V3 tests with GC and CpG correction |
| `homer_known_all.tsv`, `homer_key_motifs.tsv` | HOMER, three comparisons |
| `motif_sets/*.bed` | GC matched sets for motifs |
| `tf_expression.tsv` | factor expression in HS68 and NHDF |
| `elements_annotated.tsv.gz`, `nonTEAD1_elements_GC.tsv.gz` | element tables |
| `fig_step24_motifs_TFs.png` | main figure with motifs and factor expression |
| `fig_step23_hidden_TEAD.png` | left panel is without GC correction, where the effect is mostly GC, right panel is the neighbourhood |
