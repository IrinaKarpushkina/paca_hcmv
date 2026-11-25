#!/bin/bash
# Download processed Hi-C (.hic) and TT-seq/total RNA bigWigs for Rosencrance & Walsh 2025 (NHDF, hg38).
# Usage: bash step12_hic_polymer/scripts/fetch_hic.sh   (from repo root). Resumable (curl -C -).
set -u
B=https://ftp.ncbi.nlm.nih.gov/geo/samples
get(){ # gsm file outdir
  local gsm=$1 f=$2 d=$3; local u="$B/${gsm:0:7}nnn/$gsm/suppl/$f"
  mkdir -p "$d"; for i in 1 2 3 4 5; do curl -sS -L -C - --retry 5 -o "$d/$f" "$u" && break; sleep $((i*5)); done
  local sz=$(stat -c %s "$d/$f"); local sha=$(sha256sum "$d/$f" | cut -d' ' -f1)
  printf "%s\t%s\t%s\t%s\n" "$f" "$u" "$sz" "$sha" >> "$d/MANIFEST.tsv"; echo "done $f $sz"
}
# TT-seq (GSE284780) and total RNA (GSE284781) bigWigs: siControl-A/B, mock & MOI5, 96h rep2 and 72h rep1
for x in 69:TT09 70:TT10 71:TT11 72:TT12 77:TT17 78:TT18 79:TT19 80:TT20; do get GSM86932${x%%:*} GSM86932${x%%:*}_${x##*:}_cov_norm.bw _data_local/geo/GSE284780; done
for x in 93:TR09 94:TR10 95:TR11 96:TR12; do get GSM86932${x%%:*} GSM86932${x%%:*}_${x##*:}_cov_norm.bw _data_local/geo/GSE284781; done
for x in 01:TR17 02:TR18 03:TR19 04:TR20; do get GSM86933${x%%:*} GSM86933${x%%:*}_${x##*:}_cov_norm.bw _data_local/geo/GSE284781; done
# Hi-C: 96h MOI5 (small) first, then 72h mock/MOI5 rep1/rep2
for x in 49:HiC15 50:HiC16 38:HiC02 37:HiC01 42:HiC06 41:HiC05; do get GSM86933${x%%:*} GSM86933${x%%:*}_${x##*:}.hic _data_local/geo/GSE284783; done
echo ALL_DONE
