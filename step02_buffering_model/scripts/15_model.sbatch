#!/bin/bash
#SBATCH --job-name=cbio-model
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/model-%j.log
set -euo pipefail
# Submit from the repository root with the project environment active: mkdir -p logs && sbatch step02_buffering_model/scripts/15_model.sbatch
hostname; date -Is
python -u step02_buffering_model/scripts/15_buffering_model.py
python -u step02_buffering_model/scripts/16_model_figures.py
date -Is
