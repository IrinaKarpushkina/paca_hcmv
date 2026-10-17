#!/usr/bin/env bash
#SBATCH -J nhdf_de
#SBATCH -p cscc-cpu-p
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o /l/users/vadim.gvozdev/molecularka_reproduction_20260922/step21_nhdf_de/slurm_%j.log
set -euo pipefail
export PROJ=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
mkdir -p "$PROJ/step21_nhdf_de"
ENV="$PROJ/envs/r_de"
if [ ! -x "$ENV/bin/Rscript" ]; then
  # one-time: create the R environment on Lustre (conda/mamba/micromamba must be available on the node)
  CONDA=$(command -v micromamba || command -v mamba || command -v conda)
  "$CONDA" env create -y -p "$ENV" -f "$PROJ/envs/r_de.yml"
fi
echo "host=$(hostname) start=$(date -Is)"
"$ENV/bin/Rscript" "$PROJ/scripts/21_nhdf_de.R"
echo "end=$(date -Is)"
