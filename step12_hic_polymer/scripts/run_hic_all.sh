#!/bin/bash
# Run hic_features.py on each of the six NHDF Hi-C files, three at a time in two parallel lanes.
# The files come from `make data` (or `python -m hcmv.data download --only geo/GSE284783`).
cd "$(dirname "$0")/../.."  # the repository root
mkdir -p step12_hic_polymer/results/hic
PY=${PYTHON:-python}; D=${HCMV_DATA:-_data_local}/geo/GSE284783
run(){ f=$1; lab=$2
  [ -f "$D/$f" ] || { echo "$lab: $D/$f is missing, download the data first"; return; }
  [ -f step12_hic_polymer/results/hic/e1_100k_$lab.tsv.gz ] || $PY step12_hic_polymer/scripts/hic_features.py $D/$f $lab > step12_hic_polymer/results/hic/log_$lab.txt 2>&1
  echo "$lab $(tail -1 step12_hic_polymer/results/hic/log_$lab.txt)"; }
( run GSM8693349_HiC15.hic inf96_r1; run GSM8693338_HiC02.hic inf72_r1; run GSM8693342_HiC06.hic inf72_r2 ) &
( run GSM8693350_HiC16.hic inf96_r2; run GSM8693337_HiC01.hic mock72_r1; run GSM8693341_HiC05.hic mock72_r2 ) &
wait; echo RUN_ALL_DONE
