#!/bin/bash
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# sbatch --job-name=tracks scripts/step14.sbatch tracks
# sbatch --job-name=lstm_true scripts/step14.sbatch model cnn_bilstm true
R=${HCMV_REPO:-$SLURM_SUBMIT_DIR}  # submit from the repository root; W=$R/step14_sequence_models; cd $W
export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8; PY=$R/envs/ml/bin/python; date
if [ "$1" = tracks ]; then
  $PY -u scripts/50_build_tracks.py $R/step13_flexible_models/inputs $R/data/geo $R/data/gencode.v19.annotation.gtf.gz results/tracks.npz
else
  $PY -u scripts/51_seq_models.py results/tracks.npz $R/step13_flexible_models/inputs results $2 $3 8
fi
date
