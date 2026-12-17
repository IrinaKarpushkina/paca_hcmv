#!/bin/bash
#SBATCH --job-name=cbio-landscape
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/landscape-%j.log
set -euo pipefail
# Submit from the repository root with the project environment active: mkdir -p logs && sbatch step01_distal_landscape/scripts/13_landscape.sbatch
hostname; date -Is
python -u step01_distal_landscape/scripts/13_regulatory_landscape.py
python -u step01_distal_landscape/scripts/14_landscape_figures.py
date -Is
