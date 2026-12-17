#!/bin/bash
#SBATCH --job-name=cbio-audit
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/audit-%j.log
set -euo pipefail
source scripts/lustre_env.sh
source envs/analysis/bin/activate
set -x
hostname
python -u scripts/11_final_audit.py
lfs quota -u "$USER" /l
du -sh data envs cache figures tables
