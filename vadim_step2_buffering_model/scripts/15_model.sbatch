#!/bin/bash
#SBATCH --job-name=cbio-model
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/model-%j.log
set -euo pipefail
source scripts/lustre_env.sh
source envs/analysis/bin/activate
hostname; date -Is
python -c "import statsmodels" 2>/dev/null || python -m pip install -q --disable-pip-version-check statsmodels
python -m pip freeze > metadata/python-packages.txt
python -u scripts/15_buffering_model.py
python -u scripts/16_model_figures.py
date -Is
