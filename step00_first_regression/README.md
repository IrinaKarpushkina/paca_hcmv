# Step 0b. The first regression on buffering

This is where everything started. We took the genes that changed expression a lot after infection, found the
promoters with a TEAD1 peak, there were 5 818 of them, and by HiChIP loops counted how many distal enhancers
with and without TEAD1 each gene has. Then a simple linear model checked if the enhancers without TEAD1 protect
the gene from going down.

On 539 genes with TEAD1 loss the answer was no. Enhancers without TEAD1 did not protect anything, β = +0.011 with
p = 0.75, and the RNA drop was explained mostly by TEAD1 loss on the promoter and the total loss on enhancers. The
key Hippo targets from the paper like RASSF2, FRMD6, SERPINE1 and TGFBR2 behaved the same way as in the paper.

This model was rough. Enhancers were taken from all loops without checking that they are active, and genes only
from the changed ones, so Vadim redid the annotation in step 1 and the model in step 2. We kept the scripts as a
record, the final tables are in `step00_paper_reproduction/tables/`.

## Scripts

The preparation scripts `get_expressed.py`, `get_tss.py`, `get_tead1_genes.py` and `get_loops.py` write small
files to `step00_first_regression/data/`. The model itself is in `run_regression.py` and
`run_regression_model2.py`, and `plot_buffering_and_outliers.py` makes the figure. The `inspect_*.py` scripts just
look at the paper tables. `run_regression.py` needs `bedtools` in PATH, and `install_tools.sbatch` installed it
together with HOMER on the cluster.
