# Step 12. NHDF Hi-C and the distance to enhancers

Here we looked for the first time at real Hi-C from infected fibroblasts, from Rosencrance and Walsh 2025,
GSE284783, and asked two things. Does the penalty for a big landscape come from how far the enhancers are from
the gene and in which compartment the gene sits? And does the folding of chromatin itself change after infection?

Results and all the caveats are written in two notes. `results_hic_ru.md` is about compartments, P(s) curves and
Hi-C features of genes, and `results_distance_ru.md` is about the role of distance. The plan and the literature
review we started from are in `plan_hic_polymer.md` and `literature_and_hypotheses.md`.

## How to run

The six `.hic` files, 22 GB, are downloaded together with the rest of the data by `make data`. Features for
each file are computed by `hic_features.py`, and `scripts/run_hic_all.sh` runs it over all six. The other scripts
work on the ready tables in `results/`. Genes are moved to hg38 by the Ensembl 110 annotation in
`hg38_genes.py`, features of genes, links and compartments are built by `gene_level_hic.py`, `links_hic.py`,
`compartments_saddle.py`, `ps_compare.py`, `readthrough.py`, `gene_dH.py` and `recompute_e1.py`, and the distance
hypothesis is checked in `h_distance.py` and `h_distance2.py`. These scripts take no arguments and are started
from the repository root. The order is not strict, but `hg38_genes.py` has to go first. The script
`fetch_hic.sh` is left from the first download and is not needed anymore.
