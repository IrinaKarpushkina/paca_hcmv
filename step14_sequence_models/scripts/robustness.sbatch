#!/bin/bash
#SBATCH --job-name=s14rob
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --array=1-34
#SBATCH --output=logs/rob_%A_%a.out
#SBATCH --error=logs/rob_%A_%a.err
R=${HCMV_REPO:-$SLURM_SUBMIT_DIR}  # submit from the repository root; W=$R/step14_sequence_models; cd $W
export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8
read T A M WK < <(sed -n "${SLURM_ARRAY_TASK_ID}p" scripts/robustness_configs.tsv)
date; $R/envs/ml/bin/python -u scripts/53_robustness.py results/tracks.npz $R/step13_flexible_models/inputs results/robustness $A $M $WK $T 8; date
