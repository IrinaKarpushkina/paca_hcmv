# Step 14. Sequence models on raw genome tracks

Done on 25 November 2026.

## Question

The step 13 models see the landscape as an unordered set of elements. We wanted to know two things. Does the **order**
along the genome add anything? And will a model learn the landscape size penalty if it gets none of our elements, no
loop links and no counts, only raw tracks?

Scripts are `scripts/50_build_tracks.py` for the tracks, `51_seq_models.py` for the models, attribution and in silico
edits, and `52_figures.py`. They ran on the cluster on 8 CPU in the ML environment with pyBigWig added. The comparison
with step 13 and the figure were done locally, `results/delta_r2_seq.tsv` and `results/added_prediction_vs_size.tsv`.

## Setup

The input per gene is a window of ±500 kb around the TSS cut into 500 bins of 2 kb and flipped along the direction of
transcription, so the index grows downstream. There are 11 channels, ATAC, H3K27ac, TEAD1 and CTCF in mock and HCMV
from the pooled GEO bigWigs as log1p of the mean, the contact of the 10 kb TSS bin with each window from FitHiChIP loops
with q < 0.01 in mock and HCMV, and the number of other GENCODE v19 TSSs. There are none of our peaks, thresholds,
element to gene links or element counts.

We built a CNN with a bidirectional LSTM and a CNN with a transformer of 2 layers with learned position embeddings. Both
use attention pooling and the same gene vector of 16 features as step 13. As a control for order, the same models were
trained on tracks where the 500 bins are shuffled by a fixed random permutation in every gene, so the content is the
same and there is no order. Validation uses the same 5 whole chromosome blocks as step 13 with 2 seeds, and the outcome
is HS68 `dRNA`. For models with real order we also computed gradient times input attribution by position on held out
genes, and did in silico edits. We deleted k own active windows of the gene, where ATAC and H3K27ac in mock are both in
the top 10 % of windows and more than 4 kb from the TSS, with a median of 29 per gene. And we inserted k copies of its
own active windows into empty windows further than 20 kb from the TSS.

## Results

### Accuracy and order

| Model | Out of sample R² |
|---|---|
| gene vector only, step 13 | 0.322 |
| network on element sets, step 13 | 0.370 |
| CNN + BiLSTM, real order and shuffled | 0.364 and 0.364 |
| CNN + transformer, real order and shuffled | **0.387** and 0.347 |

Tracks add +0.042 [+0.028; +0.056] to the gene vector for the BiLSTM and +0.065 [+0.046; +0.084] for the transformer.
Order gives nothing for the BiLSTM, −0.0003 [−0.007; +0.006], and +0.041 [+0.025; +0.056] for the transformer. The
attribution shows where the gain comes from. The transformer puts 31 % of |attribution| within ±20 kb of the TSS and the
BiLSTM only 7.5 %, so the transformer finds the promoter neighbourhood. Shuffling destroys exactly what is near the TSS
and not the relative placement of far elements. By side, the BiLSTM has upstream about equal to downstream, 0.63 and
0.64, and the transformer has more downstream, 1.68 against 1.00, probably the gene body near the TSS. The transformer
with order against the step 13 element network is +0.017 [−0.001; +0.033], not significant.

### Models on raw tracks find by themselves that big landscapes fall more

This is the median gain of prediction over the gene vector by the number of HiChIP elements of the gene, a number the
models never saw.

| Elements | 1 | 2–3 | 4–5 | 6–8 | 9–12 | 13–20 | 21+ |
|---|---|---|---|---|---|---|---|
| CNN + BiLSTM | +0.04 | +0.05 | +0.05 | +0.03 | +0.01 | −0.07 | −0.16 |
| CNN + transformer | +0.06 | +0.07 | +0.07 | +0.05 | +0.01 | −0.06 | −0.15 |
| element network, step 13 | +0.07 | +0.07 | +0.07 | +0.03 | −0.03 | −0.12 | −0.39 |

It is the same convex shape, flat up to 6–8 elements and then going down, but weaker than for the model that gets the
elements themselves. The Spearman of the gain with total contact is −0.06 and −0.11 against −0.26. With shuffled order
the link is weaker, −0.02 and −0.01, because after shuffling the model can tell worse which windows are connected to the
promoter.

### In silico edits of the tracks do not reproduce the penalty

On held out genes, n = 6 830 with at least 4 active windows, the change of prediction is:

| Edit | CNN + BiLSTM | CNN + transformer |
|---|---|---|
| delete 1, 2 or 4 own active windows | +0.002, +0.004, +0.006 | 0.000, +0.001, +0.002, n.s. |
| insert 1, 2, 4 or 8 copies of own active windows | +0.003, +0.006, +0.010, +0.016 | +0.004, +0.006, +0.012, +0.023 |

Deleting slightly raises the BiLSTM prediction, which is the direction of input being a liability, but **inserting also
raises it**, so more active spots around a gene means a higher prediction, against the penalty. The effects are small,
at most 0.02 log2. Probably the active windows of raw tracks, a median of 29 per gene, are not the same as inputs linked
to the promoter by a loop, a median of 4, and an insertion copies a window to a random place where contact and context
do not fit. Also the edits push the input out of the training distribution. So this test neither confirms nor rejects
the rule, and in step 13 the similar counterfactual test on linked elements gave the expected sign, −0.15 at k = 8.

### The H1 contrast on predictions

It is −0.07 for the BiLSTM and −0.08 for the transformer against the observed −0.246, the same level as the gene
vector. Like the step 13 network, the track models do not reproduce the H1 group gap.

## Conclusion

Order along the genome adds almost nothing. The LSTM is the same with and without order, and the transformer gain comes
down to finding the TSS neighbourhood. The relative placement of far elements carries no information, which fits with
steps 12 and 13 where side and distance did not matter. Models that see only raw tracks, without our elements and links,
find the same convex dependence by themselves, genes with a big distal landscape fall more, just weaker than with
explicit knowledge of linked inputs. The direct in silico insertion test on raw tracks does not reproduce the penalty.
The penalty is visible when the model knows which spots are really linked to the promoter like in step 13, and not just
open nearby.

## Limitations

One architecture per class without hyperparameter tuning, 2 seeds and about 7 thousand genes, which is few for sequence
models. Contact comes from called FitHiChIP loops and not from the full `.hic` map, which we did not have on the cluster,
at 10 kb resolution. The shuffled control also destroys distance to the TSS, so it can not separate the order of far
elements from closeness to the promoter. The outcome is shrunken HS68 LFC and NHDF was not modelled.

## Files in `results/`

| File | Content |
|---|---|
| `report_<model>_<order>.txt`, `s14_*.out` | logs |
| `oof_*.tsv.gz` | out of sample predictions |
| `delta_r2_seq.tsv`, `added_prediction_vs_size.tsv` | comparisons |
| `attribution_*_true.tsv` | attribution by position |
| `insilico_{deletion,insertion}_*_true.tsv.gz` | in silico edits |
| `fig_step14_sequence_models.png` | figure |

The tracks file `tracks.npz` is 40 MB and is not in git, `50_build_tracks.py` makes it again.

# Step 14b. Checking known weak spots of the architectures

Scripts are `scripts/53_robustness.py` with 34 configurations in `robustness_configs.tsv`, run on the cluster with 3 seeds
each, and `scripts/54_robustness_summary.py`. Results are in `results/robustness/`, summary tables
`results/robustness_*.tsv`, the log `results/report_robustness.txt` and the figure `results/fig_step14b_robustness.png`.
ΔR² in the real data part uses a paired bootstrap over genes, which is more optimistic than over chromosomes.

We worried about a few things. A model may by design not use order or position, because convolutions with pooling and a
mean can lose it. To test this we made synthetic outcomes with a planted effect that explains 10 % of variance. In ORDER
the effect is an active spot 20 to 100 kb upstream of the TSS without a strong CTCF between it and the TSS, true for 26 %
of genes. In POSITION it is the number of active spots 50 to 150 kb downstream of the TSS. In COUNT it is the number of
active spots with contact. Gradients may also fade or get diluted on long windows, so we tried windows of ±50, ±100, ±200
and ±500 kb. Full shuffling mixes the order of far elements with closeness to the TSS, so we also shuffled only outside
±20 and ±50 kb. Pooling may lose exact position, so we tried shuffling plus a channel of the original distance. And in
silico edits may push the input out of the data, so we checked insertion and deletion on the synthetic data where the
sign is known.

## Results

### Positive controls, the reachable R² is 0.10

| Planted effect | BiLSTM: true, shuffled, with channel | Transformer: true, shuffled, with channel |
|---|---|---|
| only count needed | 0.095, 0.091, 0.093 | 0.096, 0.095, 0.092 |
| position needed, 50–150 kb | **0.034**, 0.030, 0.032 | **0.087**, 0.030, 0.030 |
| order needed, CTCF between | **0.002**, 0.001, 0.001 | **0.002**, 0.001, 0.003 |

All variants find the count, as they should. Only the transformer with real order finds the position. The BiLSTM does
not use position even where it is surely important, and the distance channel helps no model, so the shuffle plus channel
test tells nothing. The order effect with a CTCF in between is found by no architecture at this data size.

### Real ΔRNA at ±500 kb, R² and ΔR² against real order

| Variant | BiLSTM | Transformer |
|---|---|---|
| real order | 0.367 | 0.406 |
| all shuffled | +0.001 [−0.006; +0.008] | −0.052 [−0.065; −0.038] |
| shuffled outside ±20 kb | +0.012 [+0.003; +0.021] | −0.020 [−0.032; −0.008] |
| shuffled outside ±50 kb | +0.024 [+0.015; +0.033] | −0.007 [−0.018; +0.003] |
| shuffled with distance channel | 0.000 [−0.008; +0.009] | −0.044 [−0.059; −0.030] |

### Window size

The BiLSTM goes 0.393 at ±50, **0.406** at ±100, 0.398 at ±200 and 0.367 at ±500 kb, so a long window dilutes it. The
transformer goes 0.381, 0.392, 0.403 and **0.406**, a long window does not hurt it.

### Checking the in silico test

On synthetic data with a count effect where the sign is planted as plus, more linked active spots means higher y,
inserting k copies of own linked spots raises the prediction, +0.110 and +0.107 at k = 8 for 99.9 % of genes, and
deleting lowers it, −0.091 for both at k = 2. So the method works. On real ΔRNA both insertion and deletion slightly raise
the prediction of the same models, insertion at k = 8 gives +0.007 and +0.022 and deletion at k = 2 gives +0.010 and
+0.008, so the models did not learn a consistent rule about the number of linked inputs from raw tracks.

## Conclusion of 14b

The worry was right for the LSTM, its result that order does not matter means nothing. It does not use even a planted
position and gets diluted by a long window with its best R² at ±100 kb, so we do not rely on the LSTM further. The
transformer passes the position check and is not diluted. On real data its gain from order is almost all within ±50 kb
of the TSS, shuffling beyond 50 kb costs −0.007, not significant. So the position of far spots beyond 50 kb carries no
information about ΔRNA, at least at a level this model can see. About neighbourhood and relative placement, like a CTCF
between enhancer and promoter, these data can not say anything, because no architecture found such an effect even when
it was planted. So the absence of an order effect is not proven, it is just not seen. The in silico test is correct, and
on real data models on raw tracks do not reproduce the penalty for the number of inputs. The penalty holds in models
that are told explicitly which spots are linked to the promoter, steps 7, 10 and 13.
