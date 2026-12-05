#!/bin/bash
#SBATCH --job-name=s16_ctcf
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/nfs-stor/vadim.gvozdev/molecularka_reproduction_20260922/step16_coactivator_competition/logs/%x_%j.out
#SBATCH --error=/nfs-stor/vadim.gvozdev/molecularka_reproduction_20260922/step16_coactivator_competition/logs/%x_%j.err
#
# Step 16 - CTCF ChIP as an assay control for A2 (does ChIP enrichment in infected cells fall with peak strength
# for a factor that does not depend on coactivators?).
#   1. per-replicate CTCF bigWigs GSM8056991-94 from GEO (BPM on hg19, as for H3K27ac) -> $ROOT/data/geo/, md5 logged;
#   2. SRR and layout for the 4 CTCF libraries from NCBI SRA runinfo (SRX23483121-24, from GSE254741_family.soft);
#   3. viral read fraction exactly as step 8 (job 324408): first 20 M spots, bowtie2 --local on the existing hybrid
#      index hg19 + TB40/E ($ROOT/ref/hg19_TB40), counts of unmapped / viral / chrM / host nuclear, any MAPQ and q30.
# Does not source scripts/lustre_env.sh: it still points to /l/users (no longer accessible); the same variables are set here.
# Submit from anywhere:  sbatch $ROOT/step16_coactivator_competition/scripts/55_ctcf_control.sbatch
set -euo pipefail
ROOT=/nfs-stor/vadim.gvozdev/molecularka_reproduction_20260922
W=$ROOT/step16_coactivator_competition
export TMPDIR=$ROOT/tmp XDG_CACHE_HOME=$ROOT/cache PYTHONUNBUFFERED=1 HISTFILE=/dev/null
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
mkdir -p "$W"/{qc,logs,scripts} "$TMPDIR"
export PATH="$ROOT/envs/align/bin:$PATH"
# the align env was moved from /l/users: its baked-in CA path is stale -> point TLS clients to the moved bundle
export CURL_CA_BUNDLE=$ROOT/envs/align/ssl/cacert.pem SSL_CERT_FILE=$ROOT/envs/align/ssl/cacert.pem
CURL=/usr/bin/curl
NT=${SLURM_CPUS_PER_TASK:-16}; NSPOT=${NSPOT:-20000000}
IDX=$ROOT/ref/hg19_TB40; VCHR=$(head -1 "$ROOT/ref/TB40E.fa" | sed 's/^>//; s/ .*//')
echo "host $(hostname)  start $(date)"; bowtie2 --version | head -1; samtools --version | head -1
echo "viral contig: $VCHR"; ls -la "${IDX}.1.bt2"

# ---------------------------------------------------------------- 1. bigWigs
G=$ROOT/data/geo
for f in GSM8056991_CTCF_ChIP_HS68_UI_rep1 GSM8056992_CTCF_ChIP_HS68_UI_rep2 \
         GSM8056993_CTCF_ChIP_HS68_HCMV_rep1 GSM8056994_CTCF_ChIP_HS68_HCMV_rep2; do
    gsm=${f%%_*}
    if [ ! -s "$G/$f.hg19.bw" ]; then
        "$CURL" -fsSL --retry 3 -o "$G/$f.hg19.bw.part" "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8056nnn/$gsm/suppl/$f.hg19.bw"
        mv "$G/$f.hg19.bw.part" "$G/$f.hg19.bw"
    fi
    md5sum "$G/$f.hg19.bw" | tee -a "$W/qc/ctcf_bigwig_md5.txt"
done

# ---------------------------------------------------------------- 2. runs
RUNS=$W/qc/runs_ctcf.tsv
if [ ! -s "$RUNS" ]; then
    : > "$RUNS"
    for pair in CTCF_UI_rep1:GSM8056991:SRX23483121 CTCF_UI_rep2:GSM8056992:SRX23483122 \
                CTCF_HCMV_rep1:GSM8056993:SRX23483123 CTCF_HCMV_rep2:GSM8056994:SRX23483124; do
        IFS=: read -r NAME GSM SRX <<< "$pair"
        ID=$("$CURL" -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=$SRX" | grep -oE '<Id>[0-9]+' | head -1 | sed 's/<Id>//')
        "$CURL" -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=$ID&rettype=runinfo&retmode=text" > "$W/qc/runinfo_$SRX.csv"
        awk -F, -v N="$NAME" -v G="$GSM" 'NR==1{for(i=1;i<=NF;i++){if($i=="Run")r=i;if($i=="LibraryLayout")l=i;if($i=="spots")s=i};next}
             $r~/^SRR/{print N"\t"G"\t"$r"\t"(($l=="PAIRED")?"PE":"SE")"\t"$s}' "$W/qc/runinfo_$SRX.csv" >> "$RUNS"
        sleep 1
    done
fi
echo "=== runs"; cat "$RUNS"

# ---------------------------------------------------------------- 3. viral fraction (as step 8)
OUT=$W/qc/viral_fraction_ctcf.tsv
[ -s "$OUT" ] || printf 'sample\tgsm\tsrr\tlayout\treads\tunmapped\tviral\tchrM\thost_nuc\tviral_q30\tchrM_q30\thost_nuc_q30\n' > "$OUT"
while IFS=$'\t' read -r NAME GSM SRR LAY SPOTS; do
    grep -q "	$SRR	" "$OUT" && { echo "done $SRR"; continue; }
    echo "== $NAME $SRR $LAY  $(date)"
    # streamed: no FASTQ files are written (nothing to clean up on shared storage)
    if [ "$LAY" = PE ]; then IN=(--interleaved - -X 2000); SPLIT=(--split-spot); else IN=(-U -); SPLIT=(); fi
    CNT=$(fastq-dump -X "$NSPOT" "${SPLIT[@]}" -Z "$SRR" < /dev/null 2> "$W/logs/${SRR}_dump.log" \
        | bowtie2 -p "$NT" --local -x "$IDX" "${IN[@]}" 2> "$W/logs/${SRR}_bt2.log" \
        | samtools view -F 2304 - \
        | awk -v V="$VCHR" -F'\t' '
            { n++; if (and($2,4)) { u++; next }
              c = ($3==V) ? "v" : (($3=="chrM") ? "m" : "h"); a[c]++; if ($5>=30) q[c]++ }
            END { printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d", n, u, a["v"], a["m"], a["h"], q["v"], q["m"], q["h"] }')
    printf '%s\t%s\t%s\t%s\t%s\n' "$NAME" "$GSM" "$SRR" "$LAY" "$CNT" >> "$OUT"
done < "$RUNS"
echo "=== viral fraction"; column -t "$OUT"
echo "DONE $(date)"
