#!/bin/bash
# Run hic_features.py on each downloaded .hic (waits for download to finish: file listed in MANIFEST.tsv).
cd /mnt/d/mbzuai/studying/molbio/paca_studying_hcmv
PY=_data_local/venv_hic/bin/python; D=_data_local/geo/GSE284783
run(){ f=$1; lab=$2
  until grep -q "^$f" $D/MANIFEST.tsv; do sleep 30; done
  [ -f step12_hic_polymer/results/hic/e1_100k_$lab.tsv.gz ] || $PY step12_hic_polymer/scripts/hic_features.py $D/$f $lab > step12_hic_polymer/results/hic/log_$lab.txt 2>&1
  echo "$lab $(tail -1 step12_hic_polymer/results/hic/log_$lab.txt)"; }
( run GSM8693349_HiC15.hic inf96_r1; run GSM8693338_HiC02.hic inf72_r1; run GSM8693342_HiC06.hic inf72_r2 ) &
( run GSM8693350_HiC16.hic inf96_r2; run GSM8693337_HiC01.hic mock72_r1; run GSM8693341_HiC05.hic mock72_r2 ) &
wait; echo RUN_ALL_DONE
