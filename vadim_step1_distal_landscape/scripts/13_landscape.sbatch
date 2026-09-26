#!/bin/bash
#SBATCH --job-name=cbio-landscape
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/landscape-%j.log
set -euo pipefail
source scripts/lustre_env.sh
source envs/analysis/bin/activate
hostname; date -Is
python -u scripts/13_regulatory_landscape.py
python -u scripts/14_landscape_figures.py
date -Is
