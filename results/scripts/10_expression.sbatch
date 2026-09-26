#!/bin/bash
#SBATCH --job-name=cbio-expression
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --chdir=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
#SBATCH --output=/l/users/vadim.gvozdev/molecularka_reproduction_20260922/logs/expression-%j.log
set -euo pipefail
source scripts/lustre_env.sh
source envs/analysis/bin/activate
hostname
python -u scripts/10_expression_and_loci.py
