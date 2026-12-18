# Step 8, stage 1 — DANA job 324408 (viral read fraction)

Copied from DANA on 24.10.2026 (md5 checked against the cluster copies):
`$ROOT=/l/users/vadim.gvozdev/molecularka_reproduction_20260922`

| file | source on DANA |
|---|---|
| `viral_fraction.tsv`, `runs.tsv` | `$ROOT/step8_normalisation/qc/` |
| `28_viral_load_324408.out/.err` | `$ROOT/repo/logs/` |
| `28_viral_load_324407.err` | first attempt, failed while unpacking micromamba (`tar: Child returned status 2`) |
| `dana_step8_logs_ls.txt` | listing of `$ROOT/step8_normalisation/logs/` |

Job 324408: started 19.10.2026 02:29 (+04), finished `DONE` 12:52 (+04). stderr contains only
bowtie2 CPU warnings. Tools: bowtie2 2.5.5, samtools 1.24, fastq-dump 3.4.1; hybrid reference hg19 +
HCMV TB40/E (EF999921.1, 229,050 bp); first 20 M spots per run (ATAC PE → 40 M reads).

| library | viral reads | host nuclear | chrM |
|---|---|---|---|
| ATAC UI rep1 / rep2 | 0.06 % / 0.06 % | 97.3 % / 96.7 % | 1.9 % / 2.6 % |
| ATAC HCMV rep1 / rep2 | **49.5 % / 51.6 %** | 48.8 % / 46.4 % | 0.8 % / 1.2 % |
| H3K27ac UI rep1 / rep2 | 0.05 % / 0.07 % | 99.2 % / 99.2 % | 0 % |
| H3K27ac HCMV rep1 / rep2 (2 runs) | **34.8 % / 35.6 %** | 63.8 % / 62.9 % | 0 % |

Reading: the viral fraction is large (≫ 10 %), so the first exit of stage 2b does not apply.
Because the GEO bigWigs are BPM-normalised on hg19-only alignments, viral reads are not in the
denominator; the infected libraries simply carry about half (ATAC) or two thirds (H3K27ac) of the
host reads, i.e. lower effective depth. Host-only normalisation would differ from BPM by a constant
per library. Stage 2b (re-running the step-7 models on host-normalised signal) has not been done.
