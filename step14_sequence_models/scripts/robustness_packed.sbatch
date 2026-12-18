#!/bin/bash
#SBATCH --job-name=s14robp
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=logs/robp_%j.out
#SBATCH --error=logs/robp_%j.err
# runs 4 configs (lines $1..$1+3 of robustness_configs.tsv) in parallel, 4 threads each
R=${HCMV_REPO:-$SLURM_SUBMIT_DIR}  # submit from the repository root; W=$R/step14_sequence_models; cd $W
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
for n in $(seq $1 $(($1+3))); do
  line=$(sed -n "${n}p" scripts/robustness_configs.tsv); [ -z "$line" ] && continue
  read T A M WK <<< "$line"
  $R/envs/ml/bin/python -u scripts/53_robustness.py results/tracks.npz $R/step13_flexible_models/inputs results/robustness $A $M $WK $T 4 > logs/rob_cfg${n}.out 2>&1 &
done
wait; date
