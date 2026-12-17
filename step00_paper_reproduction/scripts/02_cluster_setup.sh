#!/usr/bin/env bash
set -eu
PROJECT=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
test -d /l/users/vadim.gvozdev
mkdir -p "$PROJECT"/{scripts,logs,data,metadata,figures,tables,envs,cache,tmp}
cd "$PROJECT"
printf 'PROJECT=%s\n' "$PROJECT"
squeue -u "$USER" -o '%.18i %.12P %.30j %.8T %.10M %.6D %R'
ls -l /apps/local/conda_init.sh /apps/local/anaconda2023/conda_init.sh 2>/dev/null || true
command -v python3 Rscript conda curl wget sbatch srun || true
scontrol show config | grep -E 'AccountingStorage|ClusterName'
ls /opt/slurm/bin/sacct* /usr/bin/sacct* 2>/dev/null || true
printf '\nEXISTING ENVIRONMENTS (names only)\n'
ls -d /l/users/vadim.gvozdev/* /apps/local/anaconda* 2>/dev/null || true
