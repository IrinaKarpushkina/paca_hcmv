#!/usr/bin/env bash
#SBATCH -J nhdf_qc
#SBATCH -p cscc-cpu-p
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 01:30:00
#SBATCH -o logs/%x_%j.log
# Submit from the repository root with the project environment active:
#   mkdir -p logs && sbatch step03_nhdf_external/scripts/20_nhdf_count_qc.sbatch
set -euo pipefail
echo "host=$(hostname) start=$(date -Is)"
python step03_nhdf_external/scripts/20_nhdf_count_qc.py
echo "end=$(date -Is)"
