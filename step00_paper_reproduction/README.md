# Reproduction of Sayeed, Parameswaran et al.

> This folder used to be called `results/` and sat in the root of the repository. Everything inside is kept as it
> was, including the cluster work journal (`lab_journal.ipynb`, `logs/`) and the commands with the paths of that
> cluster, which is why those paths still appear below. To simply obtain the input data, run `make data-paper`
> from the repository root; [DATA.md](../DATA.md) explains where every file comes from.

Completed on 22 September 2026 for the CBIO7102 project of Irina Karpushkina and Vadim Gvozdev. Source: [eLife, version 3](https://doi.org/10.7554/eLife.101578.3), processed data [GSE254741](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254741).

**12 JPEG images are ready:** the main computational panels of Figures 2–5 and 6E, plus two quality-control images. All 20 reference counts of genes, peaks and loops matched. This is a reconstruction of the computational panels from the published processed data, not an independent repeat of every statistical analysis: gene TPMs and BigWig matrices were recomputed, while the DESeq2, DiffBind, HOMER, Enrichr and RELI results were used exactly as the authors published them.

- [Image gallery](index.html) and the [figures](figures) folder.
- [Lab journal](lab_journal.ipynb): three cells per stage, giving the command, the actual log and the conclusions. The complete logs are in [logs](logs).
- [Methods, panel correspondence and discrepancies](reproduction_notes.md).
- [All scripts](scripts), [numerical results](tables), [the 20 reference comparisons](tables/reproduction_checks_final.tsv), [the environment](metadata/python-packages.txt).
- All GEO files are restored into `data/geo/` by `python scripts/download_geo_portable.py`.

The gallery page and the lab journal are the original Russian-language working records from September 2026 and have not been translated.

- **Project step 1:** [the pre-existing distal regulatory landscape](../step01_distal_landscape/README.md) — tables of elements, links and genes, a figure, and conclusions.
- **Project step 2:** [testing whether the landscape buffers the loss of TEAD1](../step02_buffering_model/README.md) — the model, robustness checks, a figure, and conclusions.

## What the step did

1. Downloaded the authors' processed files from GEO, their eLife supplementary tables and the GENCODE v19 annotation, and recorded the size and SHA-256 of every file.
2. Recounted the published peak, loop and gene sets and compared each count with the number stated in the paper; all 20 comparisons matched.
3. Recomputed the gene-level TPMs from the published Salmon `quant.sf` files and the BigWig signal matrices around the published peak sets.
4. Redrew the computational panels of Figures 2–5 and 6E from those recomputed values together with the authors' published statistical results.
5. Wrote down every place where the paper's figures, text and supplementary tables disagree with each other, in [reproduction_notes.md](reproduction_notes.md), instead of silently choosing one of the versions.

## Inputs

| Input | Where it comes from | How to get it |
|---|---|---|
| 66 processed GEO files, 7.47 GB (ATAC-seq peak tables, FitHiChIP loops, BigWig signal tracks, Salmon `quant.sf`, the DESeq2 differential expression table) | [GSE254741](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254741), subseries GSE254734–GSE254737 | `python scripts/download_geo_portable.py` |
| 12 eLife supplementary tables and the GENCODE v19 GTF, about 172 MB | eLife article 101578 and the GENCODE FTP site | `python scripts/download_non_geo.py` |
| The original published figures, for visual comparison only | eLife article 101578 | already in `metadata/reference_figures` |

Both download scripts use the standard library only, write into `step00_paper_reproduction/data/`, and verify the size and SHA-256 of every file against `metadata/download_manifest_verified.json`, `metadata/extra_manifest.json` and `metadata/non_geo_inputs_manifest.json`. Raw FASTQ/SRA reads, BAM files and `allValidPairs` lists were never downloaded.

## Scripts

The numbered scripts run in order. The `.sbatch` files are the Slurm wrappers; each one runs the Python or shell file with the same number.

| Script | What it does |
|---|---|
| `01_cluster_preflight.sh`, `02_cluster_setup.sh` | Check the Lustre quota, the Slurm partition and the available tools, then create the project directories. |
| `03_bootstrap.sbatch` | Build the Python 3.12 environment on a compute node. |
| `04_inventory.py` | Collect the GEO file list and the download URLs into `metadata/`. |
| `05_download.sbatch`, `05_download_processed.py` | Download the processed GEO files and check their checksums. |
| `06_inspect.sbatch`, `06_inspect_tables.py` | Read the schema of the supplementary workbooks and the headers of the GEO tables into `metadata/supplement_schema.json`. |
| `07_extra.sbatch`, `07_extra_data.py` | Download the per-replicate ATAC BigWig files and GENCODE v19. |
| `08_tables.sbatch`, `08_reproduce_tables.py` | Recount the peak and gene sets, write `tables/reproduction_checks.tsv`, and draw Figures 2A/B, 3 and 5A/B plus the published ATAC quality-control panel. |
| `09_signals.sbatch`, `09_signal_heatmaps.py` | Extract the BigWig signal matrices and draw the heatmaps of Figures 2C/D and 4A. |
| `10_expression.sbatch`, `10_expression_and_loci.py` | Recompute the gene TPMs from `quant.sf`, and draw Figures 5C/D, 6E, the genomic tracks of Figure 4B and the RNA quality-control panel. |
| `11_audit.sbatch`, `11_final_audit.py` | Add the HiChIP loop counts, write `tables/reproduction_checks_final.tsv` and `metadata/final_audit.json`, and fail if any reference count disagrees. |
| `download_geo_portable.py`, `download_non_geo.py` | Portable re-download of all inputs from the recorded manifests; these are the scripts to use outside the original cluster. |
| `plot_common.py` | Shared paths, table readers and plotting style used by scripts `08`–`11`. |
| `rerun_figures.sh` | Submit the `08`–`11` jobs to Slurm with the correct dependencies. |

The remaining helpers (`12_package_non_geo.*`, `build_lab_journal.py`, `collect_non_geo_package.sh`, `prepare_delivery.py`, `read_project_pdfs.py`, `submit_*.sh`, `validate_*.py`, `lustre_env.sh`) handle packaging, transfer and bookkeeping on the original cluster and are not needed to reproduce the figures.

## What is in tables/, figures/ and logs/

`tables/` (50 files, about 6.8 MB) holds the numerical results behind the figures:

- `reproduction_checks_final.tsv` — the 20 reference comparisons, with the observed count, the count expected from the paper, and whether they match. This is the main verification table.
- `*_group_signals.tsv` — the averaged BigWig profiles per peak category for each modality and condition (ATAC, HiChIP, TEAD1, CTCF, H3K27ac), in 1 kb and 5 kb windows.
- `gene_TPM_from_Salmon.tsv.gz`, `figure5D_TEAD_TPM.tsv`, `tx2gene_gencode19.tsv.gz`, `Salmon_annotation_audit.tsv` — the recomputed gene-level expression and the transcript-to-gene mapping it is based on.
- `human_DEGs.tsv`, `figure5B_enrichment.tsv`, `figure5C_Hippo_row_zscores.tsv`, `supp13_*.tsv.gz`, `supp2_*.tsv.gz`, `supp1_ENCODE_QC_summary.tsv.gz` — the authors' published statistics as used in the panels.
- `figure3_selected_motifs.tsv`, `figure3_motif_family_assignment.tsv.gz`, `figure4B_*.tsv`, `figure6E_*.tsv`, `HiChIP_loop_counts.tsv`, `*_unmapped_nonhuman.tsv` — the inputs of the individual panels.
- `Hippo_paper_discrepancy.tsv` — the extra significant Hippo gene that the published figure omits (see discrepancy 1 in the notes).
- `TEAD1_regulatory_landscape_and_regression.tsv` and `Phase2_TEAD1_Promoters_Clustered.tsv` belong to project steps 1 and 2, which were run in the same cluster folder and left their outputs here.

`figures/` (13 files, about 6.0 MB) holds the 12 reproduced JPEG panels — `figure2AB_accessibility_categories.jpg`, `figure2CD_ATAC_heatmaps.jpg`, `figure3_motif_enrichment.jpg`, `figure4A_multiomics_heatmap.jpg`, `figure4B_genomic_tracks.jpg`, `figure5A_gene_expression.jpg`, `figure5B_pathway_enrichment.jpg`, `figure5C_Hippo_expression.jpg`, `figure5D_TEAD_expression.jpg`, `figure6E_GWAS_enrichment.jpg`, plus the two quality-control images `QC_RNA_PCA_and_correlation.jpg` and `QC_ATAC_published.jpg`. `TEAD1_buffering_and_outliers.png` is a step 2 figure that was written into the same folder.

`logs/` (59 files, about 446 KB) holds the raw terminal output, unedited:

- `01_*.log` to `32_*.log` — the login-node transcript of each stage, in the same order as the cells of the lab journal.
- `<jobname>-<jobid>.log` — the Slurm output of each batch job (`bootstrap`, `download`, `inspect`, `extra`, `tables`, `signals`, `expression`, `audit`, `package`).
- `lustre_login_outage.log`, `non_geo_local_validation.log`, `non_geo_scp_transfer.log` — the file-system outage and the transfer checks.
- `landscape-*.log`, `model-*.log`, `strat-step2b*.log`, `gene-class-step2d*.log`, `tercile_heterogeneity.log` — Slurm logs of project steps 1 and 2, again from the same cluster folder.

## Resources and location

| Resource | Value |
|---|---|
| Processed GEO files | 7.47 GB / 6.95 GiB |
| eLife supplementary tables and GENCODE | about 172 MB |
| Signal matrices | 1.46 GiB of logical volume |
| Project on Lustre | about 9.08 GiB logical; about 19 GiB in allocated blocks |
| Environment | about 1.5 GiB in allocated blocks; Python 3.12 |
| Most demanding job | 8 CPU cores, 32 GiB RAM requested; no GPU needed |
| Computing and drawing the signal matrices | about 3 minutes after the download and preparation |
| Practical allowance for a repeat run | 8 CPU cores, 32 GiB RAM, 25–30 GiB of free space on Lustre |

The 32 GiB is the limit that was requested, not a measured peak: `sacct` could not reach the accounting service. Download time depends on the server; two of the extra eLife files timed out, and the corresponding peaks and loops were taken from GEO instead. The details are recorded in the journal.

All remote files, including the environment, the caches and the temporary files, are in:

```text
/l/users/vadim.gvozdev/molecularka_reproduction_20260922
```

Installation, downloads and analysis all ran through Slurm in `cscc-cpu-p`. The login node was used only to prepare directories, transfer files, submit jobs and check on them. No project files were kept in Home. The Lustre quota was monitored: at the end about 575.64 GiB of the 2000 GiB soft limit were in use across the whole account. The JPEG images and the accompanying results were copied to a local machine with `scp`.

## Rebuilding the figures

After connecting to DANA, with the data and the environment still in place:

```bash
cd /l/users/vadim.gvozdev/molecularka_reproduction_20260922
bash scripts/rerun_figures.sh
```

This helper script was written for later re-runs; the original computation was done as the separate jobs listed in the journal. It only submits Slurm jobs. The full path from download to verification is described in the journal and in scripts `03`–`11`.

## Scope and limits

The main computational part of the paper has been reconstructed. Visual similarity does not amount to an independent check of the authors' p-values. Some of the motif representatives and the exact source matrix of the heatmap are not specified in the publication; the choices made here are stated explicitly. The experimental blots, gels and conceptual schematics were not recreated. The originals are kept separately in `metadata/reference_figures` and are not presented as reproduction results.

Substantial inconsistencies were found: 42 significant Hippo genes in the supplementary table against 41 in the figure; ambiguity in the GWAS significance that the paper claims; and a mismatch between the text and the table in the numbers reported for TEAD1. They are recorded in the [notes](reproduction_notes.md) rather than hidden by adjusting the data. Raw reads were not downloaded. The work stopped short of testing the new hypothesis and of the NHDF, TT-seq and scRNA-seq data.
