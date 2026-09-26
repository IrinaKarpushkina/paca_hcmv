#!/bin/bash
#SBATCH --job-name=cbio-inspect
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/inspect-%j.log
set -euo pipefail
source scripts/lustre_env.sh
source envs/analysis/bin/activate
python -u scripts/06_inspect_tables.py
