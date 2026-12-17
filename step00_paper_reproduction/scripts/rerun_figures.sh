#!/usr/bin/env bash
# Run on the DANA login node after data and environment have been prepared.
# Only submits batch jobs; does not perform computations on the login node.
set -euo pipefail
PROJECT=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
cd "$PROJECT"
lfs quota -u "$USER" /l
test -f metadata/download_manifest_verified.json
test -f metadata/extra_manifest.json
tables_job=$(sbatch --parsable scripts/08_tables.sbatch)
signals_job=$(sbatch --parsable scripts/09_signals.sbatch)
expression_job=$(sbatch --parsable scripts/10_expression.sbatch)
sbatch --dependency="afterok:${tables_job}:${signals_job}:${expression_job}" scripts/11_audit.sbatch
printf 'Submitted: tables=%s signals=%s expression=%s\n' "$tables_job" "$signals_job" "$expression_job"
