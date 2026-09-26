#!/bin/bash
#SBATCH --job-name=cbio-signals
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/signals-%j.log
set -euo pipefail
source scripts/lustre_env.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
source envs/analysis/bin/activate
hostname
date -Is
python -u scripts/09_signal_heatmaps.py
date -Is
lfs quota -u "$USER" /l
