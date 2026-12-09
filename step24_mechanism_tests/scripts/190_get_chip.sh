#!/bin/bash
# Step 24, B3 of the plan: viral-protein ChIP on the host genome, hg38.
#   GSE193026 (Mlera/Kamil-style IE2-GFP work): IE2 occupancy, two standard ChIP replicates and a
#     DFF-ChIP at higher resolution, plus a Pol II ChIP from the same series as an accessibility
#     control (ChIP signal piles up at open active chromatin whatever the antibody).
#   GSE185618 (Ball et al.): UL87, a late viral protein proposed to act as a late-gene factor, and
#     an uninfected/infected Pol II ChIP pair in HFF - an independent assay for the B2 result.
set -euo pipefail
D=/nfs-stor/irina.karpushkina/hcmv/repo/_data_local/geo/chip_viral
mkdir -p "$D"; cd "$D"
get() {  # $1 = GSMnnn dir, $2 = file name
  [ -s "$2" ] && { echo "have $2"; return; }
  echo "=== $2 $(date +%H:%M:%S)"
  curl -sfL --retry 5 --retry-delay 10 -o "$2.part" \
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/$1/suppl/$2" && mv "$2.part" "$2"
}
get GSM5771nnn/GSM5771621 GSM5771621_Pol_II_ChIP.hg38.bw
get GSM5771nnn/GSM5771622 GSM5771622_IE2-GFP_Standard_ChIP_Rep_1.hg38.bw
get GSM5771nnn/GSM5771623 GSM5771623_IE2-GFP_Standard_ChIP_Rep_2_hg38.bw
get GSM5771nnn/GSM5771625 GSM5771625_Native_IE2-GFP_DFF-ChIP.hg38.bw
get GSM5620nnn/GSM5620722 GSM5620722_Exp4_HFF_Towne_UL87_hg38.bw
get GSM5620nnn/GSM5620715 GSM5620715_Exp3_HFF_Pol-II_hg38.bw
get GSM5620nnn/GSM5620717 GSM5620717_Exp3_HFF_TB40e_Pol-II_hg38.bw
ls -la *.bw
echo "chip download done $(date)"
