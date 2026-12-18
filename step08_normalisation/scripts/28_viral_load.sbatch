#!/bin/bash
#SBATCH --job-name=hcmv_norm
#SBATCH --partition=cscc-cpu-p
#SBATCH --qos=cscc-cpu-qos
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=16:00:00
#SBATCH --output=logs/28_viral_load_%j.out
#SBATCH --error=logs/28_viral_load_%j.err
#
# Step 8, stage 1 — option 3 ("normalisation artefact").
#
# Important: the bigWig files in GEO (GSE254741) are aligned to hg19 ONLY and are
# BPM-normalised (deepTools bamCoverage --normalizeUsing BPM). Viral reads hardly
# align to hg19 at all and do not enter the BPM denominator, so a full-scale
# "hostnorm" recomputation is not needed: host normalisation = BPM / (the fraction
# of host reads among those aligned to hg19), i.e. a per-library constant. It is
# enough to estimate the read fractions accurately — a subsample suffices for that.
#
# What it does:
#   1. hybrid index hg19 + HCMV TB40/E-BAC4 (EF999921.1), bowtie2;
#   2. the first NSPOT spots of each run from SRA (fastq-dump -X);
#   3. bowtie2 → counting: unaligned, viral, chrM, nuclear host (any MAPQ and q30);
#   4. the table qc/viral_fraction.tsv.
# Run (from repo/):  mkdir -p logs && sbatch step08_normalisation/scripts/28_viral_load.sbatch
set -euo pipefail
set -o noclobber

ROOT=${HCMV_WORK:-$PWD}  # a scratch folder for the alignment, by default the repository root
mkdir -p "$ROOT"  # on the original cluster this also moved TMPDIR and caches to Lustre
cd "$SLURM_SUBMIT_DIR"
WORK=$ROOT/step8_normalisation
REF=$ROOT/ref
NSPOT=${NSPOT:-20000000}
NT=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$WORK"/{fastq,qc,logs} "$REF"
L=$WORK/logs

# ---------------------------------------------------------------- 0. environment
MM=$ROOT/envs/bin/micromamba
ENV=$ROOT/envs/align
export MAMBA_ROOT_PREFIX=$ROOT/envs/mamba_root
if [ ! -x "$ENV/bin/bowtie2" ]; then
    mkdir -p "$ROOT/envs/bin"
    if [ ! -x "$MM" ]; then
        curl -fsSL -o "$MM.tmp" https://github.com/mamba-org/micromamba-releases/releases/download/2.0.5-0/micromamba-linux-64 \
            && chmod +x "$MM.tmp" && mv "$MM.tmp" "$MM" || rm -f "$MM.tmp"
    fi
    PKGS="sra-tools bowtie2 samtools pigz"
    if [ -x "$MM" ]; then
        "$MM" create -y -p "$ENV" -c conda-forge -c bioconda --strict-channel-priority $PKGS >| "$L/env_build.log" 2>&1
    else
        module load anaconda3
        conda create -y -p "$ENV" --override-channels -c conda-forge -c bioconda $PKGS >| "$L/env_build.log" 2>&1
    fi
fi
export PATH="$ENV/bin:$PATH"
bowtie2 --version | head -1; samtools --version | head -1; fastq-dump --version | tail -2

# ---------------------------------------------------------------- 1. reference
HG19="$REF/hg19.fa"
TB40="$REF/TB40E.fa"           # HCMV TB40/E-BAC4, GenBank EF999921.1
IDX="$REF/hg19_TB40"
if [ ! -s "$HG19" ]; then
    rm -f "$REF/hg19.fa.gz"
    wget -q -O "$REF/hg19.fa.gz" https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz
    pigz -d -p 8 "$REF/hg19.fa.gz"
fi
if [ ! -s "$TB40" ]; then
    wget -q -O "$TB40" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=EF999921.1&rettype=fasta&retmode=text"
fi
VCHR=$(head -1 "$TB40" | sed 's/^>//; s/ .*//')
echo "viral contig: $VCHR ($(grep -v '^>' "$TB40" | tr -d '\n' | wc -c) bp)"
if [ ! -s "${IDX}.1.bt2" ] && [ ! -s "${IDX}.1.bt2l" ]; then
    cat "$HG19" "$TB40" >| "$REF/hg19_TB40.fa"
    date; bowtie2-build --threads "$NT" "$REF/hg19_TB40.fa" "$IDX" >| "$L/bowtie2_build.log" 2>&1; date
fi

# ---------------------------------------------------------------- 2. libraries
# GSM -> SRR checked against the NCBI SRA runinfo on 19.10.2026. ATAC — paired 2x151, H3K27ac — single.
# GSM8056990 has two runs: they are counted separately and summed at stage 2.
cat >| "$WORK"/qc/runs.tsv <<'TSV'
ATAC_UI_rep1	GSM8056975	SRR27811457	PE
ATAC_UI_rep2	GSM8056976	SRR27811456	PE
ATAC_HCMV_rep1	GSM8056977	SRR27811455	PE
ATAC_HCMV_rep2	GSM8056978	SRR27811454	PE
K27_UI_rep1	GSM8056987	SRR27819696	SE
K27_UI_rep2	GSM8056988	SRR27819695	SE
K27_HCMV_rep1	GSM8056989	SRR27819694	SE
K27_HCMV_rep2	GSM8056990	SRR27819692	SE
K27_HCMV_rep2	GSM8056990	SRR27819693	SE
TSV

OUT="$WORK"/qc/viral_fraction.tsv
[ -s "$OUT" ] || printf 'sample\tgsm\tsrr\tlayout\treads\tunmapped\tviral\tchrM\thost_nuc\tviral_q30\tchrM_q30\thost_nuc_q30\n' >| "$OUT"
while read -r NAME GSM SRR LAY; do
    grep -q "	$SRR	" "$OUT" && { echo "done $SRR"; continue; }
    echo "== $NAME $SRR $LAY  $(date)"
    rm -f "$WORK/fastq/${SRR}"*.fastq
    fastq-dump -X "$NSPOT" --split-3 -O "$WORK/fastq" "$SRR" >| "$L/${SRR}_dump.log" 2>&1
    if [ "$LAY" = PE ]; then
        IN=(-1 "$WORK/fastq/${SRR}_1.fastq" -2 "$WORK/fastq/${SRR}_2.fastq" -X 2000)
    else
        IN=(-U "$WORK/fastq/${SRR}.fastq")
    fi
    # --local: ATAC 2x151 with soft-clipping of the adapters in place; -F 2304 — no secondary/supplementary.
    CNT=$(bowtie2 -p "$NT" --local -x "$IDX" "${IN[@]}" 2>| "$L/${SRR}_bt2.log" \
        | samtools view -F 2304 - \
        | awk -v V="$VCHR" -F'\t' '
            { n++; if (and($2,4)) { u++; next }
              c = ($3==V) ? "v" : (($3=="chrM") ? "m" : "h"); a[c]++; if ($5>=30) q[c]++ }
            END { printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d", n, u, a["v"], a["m"], a["h"], q["v"], q["m"], q["h"] }')
    printf '%s\t%s\t%s\t%s\t%s\n' "$NAME" "$GSM" "$SRR" "$LAY" "$CNT" >> "$OUT"
    rm -f "$WORK/fastq/${SRR}"*.fastq
done < "$WORK"/qc/runs.tsv

echo "=== viral fraction ==="; column -t "$OUT"
echo DONE "$(date)"
