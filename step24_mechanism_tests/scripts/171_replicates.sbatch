#!/bin/bash
#SBATCH --job-name=hcmv_viral_reps
#SBATCH --partition=cscc-cpu-p
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/nfs-stor/irina.karpushkina/hcmv/repo/logs/viral_reps_%j.out
# Step 24, D3 of the plan: the viral-contact map on the Hi-C replicates step 19 did not use.
#
# GEO titles, checked 2026-12-06:
#   HiC01 = 72h Mock Rep1   (step 19 used it as the mock)
#   HiC02 = 72h MOI5 Rep1   (step 19's inf72_r1)
#   HiC05 = 72h Mock Rep2   <- new, second mock
#   HiC06 = 72h MOI5 Rep2   <- new, a true replicate of inf72_r1 at the same hour
#   HiC15 = 96h MOI5 Rep1   <- new
#   HiC16 = 96h MOI5 Rep2   (step 19's inf96_r2)
set -euo pipefail
P=/nfs-stor/irina.karpushkina/sw/conda/envs/hcmv/bin/python
R=/nfs-stor/irina.karpushkina/hcmv/repo
D=$R/_data_local/geo/GSE284783
O=$R/step19_viral_contacts/results
cd "$R"
for S in GSM8693342_HiC06:inf72_r2 GSM8693349_HiC15:inf96_r1 GSM8693341_HiC05:mock72_r2; do
  F=${S%%:*}; L=${S##*:}
  echo "=== $F -> $L  $(date)"
  $P step19_viral_contacts/scripts/90_viral.py "$D/$F.hic" "$L" "$O"
done
echo "all done $(date)"
