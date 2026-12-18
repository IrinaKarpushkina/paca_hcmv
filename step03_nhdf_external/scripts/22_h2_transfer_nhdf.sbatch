#!/usr/bin/env bash
#SBATCH -J h2_nhdf
#SBATCH -p cscc-cpu-p
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 00:30:00
#SBATCH -o logs/%x_%j.log
# Submit from the repository root with the project environment active:
#   mkdir -p logs && sbatch step03_nhdf_external/scripts/22_h2_transfer_nhdf.sbatch
set -euo pipefail
python step03_nhdf_external/scripts/22_h2_transfer_nhdf.py
