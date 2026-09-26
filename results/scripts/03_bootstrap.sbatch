#!/bin/bash
#SBATCH --job-name=cbio-bootstrap
#SBATCH --partition=cscc-cpu-p
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/bootstrap-%j.log
set -euo pipefail
source scripts/lustre_env.sh
set -x
hostname
date -Is
lfs quota -u "$USER" /l
python3 --version
python3 -m venv "$PROJECT/envs/analysis"
source "$PROJECT/envs/analysis/bin/activate"
python -m pip install --disable-pip-version-check numpy pandas scipy matplotlib seaborn openpyxl requests beautifulsoup4 pyBigWig matplotlib-venn
python -m pip freeze > metadata/python-packages.txt
python -u scripts/04_inventory.py
date -Is
