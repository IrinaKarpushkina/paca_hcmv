#!/bin/bash
#SBATCH --job-name=cbio-download
#SBATCH --partition=cscc-cpu-p
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/download-%j.log
set -euo pipefail
source scripts/lustre_env.sh
source envs/analysis/bin/activate
set -x
hostname
lfs quota -u "$USER" /l
python -u scripts/05_download_processed.py
lfs quota -u "$USER" /l
du -sh data envs cache
