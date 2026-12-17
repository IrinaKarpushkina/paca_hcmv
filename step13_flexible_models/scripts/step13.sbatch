#!/bin/bash
#SBATCH --job-name=s13_%x
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# usage: sbatch --job-name=gbm scripts/step13.sbatch 41_gbm.py   |   sbatch --job-name=set scripts/step13.sbatch 42_set_model.py
R=${HCMV_REPO:-$SLURM_SUBMIT_DIR}  # submit from the repository root
W=$R/step13_flexible_models
cd $W
export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8
date; $R/envs/ml/bin/python -u scripts/$1 inputs results 8; date
