#!/usr/bin/env bash
#SBATCH -J h2_nhdf
#SBATCH -p cscc-cpu-p
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 00:30:00
#SBATCH -o /l/users/vadim.gvozdev/molecularka_reproduction_20260922/step22_h2_nhdf/slurm_%j.log
set -euo pipefail
export PROJ=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
mkdir -p "$PROJ/step22_h2_nhdf"
"$PROJ/envs/analysis/bin/python" "$PROJ/scripts/22_h2_transfer_nhdf.py"
