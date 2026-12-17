#!/bin/bash
#SBATCH --job-name=cbio-transfer
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/package-%j.log
set -euo pipefail
source scripts/lustre_env.sh
hostname
date -Is
lfs quota -u "$USER" /l
python3 -u scripts/12_package_non_geo.py
lfs quota -u "$USER" /l
date -Is
