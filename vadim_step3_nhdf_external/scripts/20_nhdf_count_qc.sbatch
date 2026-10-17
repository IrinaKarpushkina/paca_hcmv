#!/usr/bin/env bash
#SBATCH -J nhdf_qc
#SBATCH -p cscc-cpu-p
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 01:30:00
#SBATCH -o /l/users/vadim.gvozdev/molecularka_reproduction_20260922/step20_nhdf_qc/slurm_%j.log
set -euo pipefail
export PROJ=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
mkdir -p "$PROJ/step20_nhdf_qc"
PY="$PROJ/envs/analysis/bin/python"
[ -x "$PY" ] || PY=python3
echo "host=$(hostname) python=$PY start=$(date -Is)"
"$PY" -c 'import pandas, numpy; print("pandas", pandas.__version__)'
"$PY" "$PROJ/scripts/20_nhdf_count_qc.py"
echo "end=$(date -Is)"
