# Distal enhancers and gene vulnerability after HCMV infection

This is our project for the CBIO7102 course at MBZUAI, fall 2026. Authors are Irina Karpushkina and Vadim Gvozdev.

## What is it about

When human cytomegalovirus infects fibroblasts it kicks the transcription factor TEAD1 out of its places on
chromatin, and the genes that depend on TEAD1 go down. This was shown by Sayeed et al. in eLife 2024. We started
from a simple question. Imagine two genes that lost the same amount of TEAD1, but one of them has a lot of other
active enhancers around it without TEAD1 and the other one has not. Will the first gene fall less? We expected
that the extra enhancers work like a safety cushion.

It turned out the other way round. Genes with a big distal landscape fall stronger, and it does not matter if
TEAD1 sits on these enhancers or not. After infection the output of all distal elements gets weaker at once, so
the more enhancers a gene relies on, the more it loses. The TEAD1 loss from the paper is reproduced too, but it
is only one of two axes. Later we checked this effect on independent data like NHDF cells, single cell RNA,
PRO-seq and Hi-C with the viral genome, and found that it appears very early, before the viral DNA replication,
that some promoters protect a gene from it, and that close to the viral genome it almost disappears.

A short summary of all results with numbers is in [PROJECT_SUMMARY.md](PROJECT_SUMMARY.md), and the whole story
is told in [docs/SYNTHESIS.md](docs/SYNTHESIS.md). The final report is the CBIO7102 course report "Pre-existing
regulatory landscape and loss of TEAD1-dependent expression in HCMV-infected fibroblasts" (I. Karpushkina and
V. Gvozdev, MBZUAI, December 2026).

## Reproduce the report in about a minute

You need [pixi](https://pixi.sh) (`curl -fsSL https://pixi.sh/install.sh | bash`), Linux or macOS, about 1.5 GB
of disk for the environment and no data download.

```bash
git clone https://github.com/IrinaKarpushkina/paca_hcmv.git
cd paca_hcmv
pixi install --locked     # the exact environment from pixi.lock, ~1 min
pixi run reproduce        # ~1 min
```

`reproduce` recomputes the gene table and the main model of step 7 from the intermediate tables of steps 1, 2
and 6, redraws every figure of the report, rebuilds Table 1 and then checks that every number quoted in the
report and every regenerated table agrees with what we committed. It ends with `all results reproduced`.

| Output | What it is |
|---|---|
| `outputs/figures/fig1_landscape_size.png` ... `fig5_viral_contacts.png` | Figures 1 to 5 of the report |
| `outputs/tables/table1.tsv` | Table 1, the landscape penalty under the robustness checks |
| `outputs/tables/report_numbers.tsv` | every number quoted in the report, its source file, the script that wrote it and whether it matches |

The figures are also written back to the step folders where they were made, so after the run `git status` shows
a few PNG files and gzipped tables as modified. That only means they were rewritten; `pixi run check` compares
their content. `git checkout -- .` returns everything to the committed state.

Single tasks are `pixi run fig1` ... `fig5`, `table1`, `check` and `core`, and `pixi task list` shows all of
them. `pixi run journal` rebuilds the step 0 lab journal
([notebook](step00_paper_reproduction/lab_journal.ipynb), [gallery](step00_paper_reproduction/index.html)) and
re-checks the checksums of the files delivered with it. On a Slurm cluster run them through the scheduler, for
example `srun -p <cpu partition> -c 2 pixi run reproduce`.

### Going further back, to the raw public data

Each step keeps its intermediate tables in `stepNN_*/results/`, which is what makes the fast route possible.
To recompute a step from raw data, download its inputs by accession. Every file has its URL and SHA-256 in
`config/data_manifest.tsv` and the download checks it:

```bash
pixi run data-list                              # what exists, where it comes from, what you already have
pixi run download -- --only geo/GSE113394       # one dataset, here PRO-seq of HFF
pixi run download                               # everything for steps 4 to 24, about 34 GB
pixi run download-paper                         # the Sayeed et al. files for steps 0 to 3, about 7.6 GB
pixi run verify                                 # re-check checksums
```

Where every file comes from and how big it is, is written in [DATA.md](DATA.md). Steps that read bigWig, `.hic`
or single-cell matrices need the `full` environment (Linux only), for example
`pixi run -e full python step19_viral_contacts/scripts/90_viral.py ...`. A few small tables that our own scripts
derived early in the project are shipped in [data_snapshot/](data_snapshot/) and `pixi run restore-cache` puts
them in place.

### Rebuild everything from nothing

If you would rather trust nothing that is committed here, throw it away and build it again:

```bash
pixi run clean-all        # delete the downloaded data and every table, figure and log the steps wrote
pixi run download         # fetch the raw data again by accession, checking SHA-256
pixi run pipeline-list    # the stages that will run, and whether their data is present
pixi run pipeline         # run them in order, logging to logs/pipeline/
pixi run check            # compare the result with the numbers printed in the report
```

`pixi run rebuild` does all of that in one command. Expect hours rather than minutes, and about 45 GB of disk.
Nothing is lost by cleaning: the data are public and the deleted files are in git, so `git checkout -- .`
brings the committed versions back.

The stages are listed in [config/pipeline.tsv](config/pipeline.tsv), one line per command, with the data it
needs and the environment it runs in. They cover steps 15 and 18 to 24, which is the chain that produces
figures 2 to 5 and most of Table 1 from the raw public data. **Steps 0 to 14 and 16 are not in the pipeline**,
because they need tools outside the pixi environments or a cluster-sized machine: HOMER for the motif work of
steps 4 and 5, R with DESeq2 for the NHDF differential expression of step 3, bowtie2 and the SRA toolkit for the
viral read fraction of step 8, and 64 GB of memory for the single-cell load and the models of steps 13 and 14.
Each of those steps documents its own commands in its README, and the ones that were run under Slurm keep their
`.sbatch` files. Their outputs are committed, so the pipeline above can start from them.

### Hardware

The fast route runs on a laptop: one core, under 2 GB of memory, about a minute. Recomputing everything needs
about 45 GB of disk; most steps run with 16 GB of memory, while Hi-C (steps 12, 19, 24), single cells (15) and
the models of steps 13 and 14 were run on the MBZUAI cluster with up to 64 GB and come with `.sbatch` files.

### What is in the repository

`pixi.toml` and `pixi.lock` define the environment and the tasks, `scripts/` holds the small scripts behind the
`reproduce` task, `config/data_manifest.tsv` lists every input file and `src/hcmv` is a small shared package
that knows where the data lives. The analysis itself is in `step00_*` to `step24_*`, described below.

### License, citation and contact

Code is under the MIT license ([LICENSE](LICENSE)), text and figures under CC BY 4.0. All data are public and
remain under the terms of their providers (GEO, eLife, ENCODE, ChIP-Atlas, MSigDB, JASPAR). How to cite is in
[CITATION.cff](CITATION.cff). Questions and comments are welcome as GitHub issues in this repository.

The older route with conda (`environment.yml`, `requirements-lock.txt`, `make data`) still works and records
the environment of our last cluster run.

All scripts are started from the root of the repository. For example this is how step 17 is recomputed:

```bash
python step17_gene_groups/scripts/70_groups.py
```

Which scripts a step has, in which order to run them and what arguments they need is written in the README
inside the step folder. Intermediate tables of every step are in its `results/` folder. We kept them in git on
purpose, because later steps read them as input, so you can rerun any single step without recomputing
everything from the very beginning.

## How the repository is organised

In the root there are this README, DATA.md and PROJECT_SUMMARY.md, the conda environment in `environment.yml`
and the exact package versions of our last run in `requirements-lock.txt`. The Makefile has shortcuts for
installing, downloading and checking the data. The folder `config/` keeps the list of data files with their
addresses and checksums, and `src/hcmv` is a small shared package that knows where the data lives and how to get
it. The analysis itself is in the folders `step00_...` to `step24_...`, each one has its own README, a `scripts/`
folder and a `results/` folder; the scripts of the report figures live in the step they belong to, so figures
4a,b and 4c,d come from `step21_promoter_motifs/scripts/112_fig_promoter.py` and
`step22_other_factors/scripts/122_fig_factors.py`. `docs/` has the synthesis, the audit of external data and
notes about the software versions. Earlier interim reports, slides and working plans were removed from the
tree and stay in the git history.

The step numbers are the same as we use in the reports. Vadim reproduced the paper and did steps 1 to 10 and 13
to 16. Ira did the first regression and steps 11, 12 and 17 to 24.

| Step | What we wanted to find out |
|---|---|
| [00 paper reproduction](step00_paper_reproduction/) | reproduce the computational panels of the Sayeed et al. paper |
| [00 first regression](step00_first_regression/) | the first rough regression on buffering, where everything started |
| [01 distal landscape](step01_distal_landscape/) | find active distal elements and link them to genes by HiChIP |
| [02 buffering model](step02_buffering_model/) | test the buffering hypothesis, it failed and the sign is opposite |
| [03 nhdf external](step03_nhdf_external/) | does the effect hold in other fibroblasts, NHDF TT-seq and total RNA |
| [04 nontead1 elements](step04_nontead1_elements/) | why elements without TEAD1 go down too |
| [05 ebox program](step05_ebox_program/) | check the TWIST and E-box program |
| [06 h1 explain](step06_h1_explain/) | what does not explain the opposite sign: promoter, gene architecture, loops |
| [07 h1 mechanism](step07_h1_mechanism/) | main model, the size of the distal input matters and not its composition |
| [08 normalisation](step08_normalisation/) | is the effect made by signal normalisation or by viral reads |
| [09 contact vs mark](step09_contact_vs_mark/) | contact with the enhancer as a second independent axis |
| [10 alternatives](step10_alternatives/) | other explanations and robustness |
| [11 nonlinear](step11_nonlinear/) | nonlinear models and saturation |
| [12 hic polymer](step12_hic_polymer/) | NHDF Hi-C, distances, compartments, polymer models |
| [13 flexible models](step13_flexible_models/) | flexible models like GBM and deep sets find nothing new |
| [14 sequence models](step14_sequence_models/) | models on sequence and on the order of elements |
| [15 single cell](step15_single_cell/) | preregistered check on single cell data |
| [16 coactivator competition](step16_coactivator_competition/) | competition for coactivators and protection by promoters |
| [17 gene groups](step17_gene_groups/) | resistant and vulnerable genes at the same landscape size |
| [18 infection stage](step18_infection_stage/) | at which stage of infection the penalty switches on |
| [19 viral contacts](step19_viral_contacts/) | where the viral genome touches host chromosomes and what happens there |
| [20 bystanders](step20_bystanders/) | cells without virus and the role of interferon |
| [21 promoter motifs](step21_promoter_motifs/) | which promoters protect a gene, GABPA, NRF1 and YY1 |
| [22 other factors](step22_other_factors/) | is there a second TEAD1 among other factors |
| [23 cell states](step23_cell_states/) | Hallmark programs across cell states |
| [24 mechanism tests](step24_mechanism_tests/) | last checks of the mechanism with PRO-seq, IE2, replicates and null models |

## Shared code

Almost every script is self contained, so you can read it from top to bottom without jumping between files. Only
what is really shared went to `src/hcmv`. The module `hcmv.paths` knows where the repository root is, where the
data is and where the results of each step are, and `hcmv.data` downloads and checks the data by the list in
`config/`. You can move the data folder anywhere you like and point to it with the variable `HCMV_DATA`.

## Good to know before you start

The scripts of the first steps were written on different machines with different folder layouts. We changed the
paths to one common scheme, but steps 0 to 3 and a part of step 8 were not rerun completely after that, so please
treat their `results/` as the reference and the scripts as a record of how the result was made. Steps 4 to 24
were computed on the data from `_data_local/` that is described in DATA.md, and steps 17 to 22, step 24 and the
check of the main model of step 7 were done in December 2026 on exactly the files whose checksums are in
`config/`.

Steps that need a lot of memory or read alignment, this is 8, 13 to 16 and 24, come with `.sbatch` files for
Slurm. Submit them from the repository root after creating a `logs/` folder.
