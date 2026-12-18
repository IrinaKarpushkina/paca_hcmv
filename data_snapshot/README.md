# Small derived caches

These four files are not public downloads. They were computed by our own scripts in October 2026 from public
inputs and later steps read them from `_data_local/cache/`. They are kept here (4.4 MB in total) so that the main
model of step 7 can be recomputed without the 34 GB download. `pixi run restore-cache` copies them into the data
folder (`_data_local/` or `$HCMV_DATA`) after checking `SHA256SUMS`.

| File | Written by | Read by |
|---|---|---|
| `cache/element_motifs.tsv.gz` | `step05_ebox_program/scripts/25_ebox_program.py` (motif scan of the 44,012 distal elements, hg19) | steps 5, 7, 9, 11, 13 |
| `cache/profiles.npz` | `step05_ebox_program/scripts/25_ebox_program.py` (signal profiles around elements) | step 5 |
| `cache/gene_features.tsv.gz` | `step06_h1_explain/scripts/26_h1_explain.py` | step 6 |
| `cache/gene_loops.tsv.gz` | `step06_h1_explain/scripts/26_h1_explain.py` | step 6 |

To rebuild them from scratch instead, download the data (`pixi run download`) and run the two scripts above in
the `full` environment.
