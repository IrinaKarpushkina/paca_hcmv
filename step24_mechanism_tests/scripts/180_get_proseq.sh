#!/bin/bash
# Step 24, B2 of the plan: PRO-seq coverage from GSE113394 (Parida et al.), hg38, fibroblasts.
# Cell type is HFF (human foreskin fibroblast), the same lineage as HS68. Four DMSO libraries make two infected/uninfected pairs; the flavopiridol arms are left alone.
#   GSM3104909 uninfected (TB40/E experiment)      GSM3104910 4 h TB40/E
#   GSM3104912 uninfected (Towne experiment)       GSM3104914 96 h Towne
set -euo pipefail
D=/nfs-stor/irina.karpushkina/hcmv/repo/_data_local/geo/GSE113394
mkdir -p "$D"; cd "$D"
for F in \
  GSM3104909/GSM3104909_PRO-Seq-DMSO-UninfTB40E-hg38-FW.bw \
  GSM3104909/GSM3104909_PRO-Seq-DMSO-UninfTB40E-hg38-RV.bw \
  GSM3104910/GSM3104910_PRO-Seq-DMSO-4hTB40E-hg38-FW.bw \
  GSM3104910/GSM3104910_PRO-Seq-DMSO-4hTB40E-hg38-RV.bw \
  GSM3104912/GSM3104912_UninfTowne-DMSO-hg38-PRO-Seq-dedup-FW.bw \
  GSM3104912/GSM3104912_UninfTowne-DMSO-hg38-PRO-Seq-dedup-RV.bw \
  GSM3104914/GSM3104914_96hTowne-DMSO-hg38-PRO-Seq-dedup-FW.bw \
  GSM3104914/GSM3104914_96hTowne-DMSO-hg38-PRO-Seq-dedup-RV.bw ; do
  N=$(basename "$F")
  [ -s "$N" ] && { echo "have $N"; continue; }
  echo "=== $N $(date +%H:%M:%S)"
  curl -sfL --retry 5 --retry-delay 10 -o "$N.part" \
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3104nnn/${F%%/*}/suppl/${F##*/}"
  mv "$N.part" "$N"
done
ls -la *.bw
echo "proseq download done $(date)"
