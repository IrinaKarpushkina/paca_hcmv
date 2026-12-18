# Step 6. What does not explain the opposite sign

After step 3 it was clear that genes with a small TEAD1 share and a big landscape without TEAD1 fall stronger
than genes that rely only on TEAD1, about 0.27 log2 at equal TEAD1 loss. Steps 4 and 5 showed that the reason is
not that their non TEAD1 enhancers fall more themselves. Here we went through the other obvious explanations.

We tested four ideas. Maybe any big hub is vulnerable and TEAD1 has nothing to do with it. Maybe the difference
sits on the promoter. Maybe it is gene architecture like length, promoter CpG or number of exons, because the
virus shuts off host transcripts not evenly. And maybe the genes lose their HiChIP loops. Promoter, architecture
and loops did not explain the effect, and the penalty for a big landscape was the same with TEAD1 and without it.
This is what lead us to the model of step 7.

## How to run

The script has three stages and each can be run separately:

```bash
python step06_h1_explain/scripts/26_h1_explain.py features
python step06_h1_explain/scripts/26_h1_explain.py loops
python step06_h1_explain/scripts/26_h1_explain.py models
```

It needs the bigWigs and `hg19.2bit` from `_data_local/bw/` and the loop table `supp5.xlsx` from
`_data_local/elife/`. All numbers are written to `results/report.txt`, and the final table of effects goes to
`results/H1_effect_after_adjustment.tsv`.
