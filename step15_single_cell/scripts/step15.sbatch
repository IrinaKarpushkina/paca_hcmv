#!/bin/bash
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
R=${HCMV_REPO:-$SLURM_SUBMIT_DIR}  # submit from the repository root; W=$R/step15_single_cell; cd $W
date; $R/envs/ml/bin/python -u scripts/$1 "${@:2}"; date
