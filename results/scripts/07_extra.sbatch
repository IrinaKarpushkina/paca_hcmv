#!/bin/bash
#SBATCH --job-name=cbio-extra
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/extra-%j.log
set -euo pipefail
source scripts/lustre_env.sh
source envs/analysis/bin/activate
python -u scripts/07_extra_data.py
lfs quota -u "$USER" /l
