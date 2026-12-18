#!/usr/bin/env bash
#SBATCH -J nhdf_de
#SBATCH -p cscc-cpu-p
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x_%j.log
# Submit from the repository root with the project environment active:
#   mkdir -p logs && sbatch step03_nhdf_external/scripts/21_nhdf_de.sbatch
set -euo pipefail
# DESeq2 and fgsea live in their own small R environment, created once next to the data.
ENV="${HCMV_R_ENV:-_data_local/envs/r_de}"
if [ ! -x "$ENV/bin/Rscript" ]; then
  CONDA=$(command -v micromamba || command -v mamba || command -v conda)
  "$CONDA" env create -y -p "$ENV" -f step03_nhdf_external/envs/r_de.yml
fi
echo "host=$(hostname) start=$(date -Is)"
"$ENV/bin/Rscript" step03_nhdf_external/scripts/21_nhdf_de.R
echo "end=$(date -Is)"
