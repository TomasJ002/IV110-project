#!/bin/bash
#PBS -N 03b_map_linear_Col0
#PBS -l select=1:ncpus=16:mem=32gb:scratch_local=100gb
#PBS -l walltime=01:00:00
#PBS -j oe

set -euo pipefail

# === ACTIVATE SHARED TEAM ENVIRONMENT (reads_runtime) ===
PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
export PATH="$PROJECT_DIR/tools/reads_runtime/bin:$PATH"

# Verify that bwa and samtools are executable
for TOOL in bwa samtools; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: '$TOOL' is not executable in $PROJECT_DIR/tools/reads_runtime/bin"
        exit 1
    fi
done

echo "Using bwa:      $(which bwa)"
echo "Using samtools: $(which samtools)"

# === CONFIGURATION ===
THREADS=16
SAMPLE_NAME="SRR33482131"

# Nuclear-only Col-0 linear reference FASTA
LINEAR_REF="$PROJECT_DIR/Col0_nuclear.fna"
FASTQ_DIR="$PROJECT_DIR/02_short_read_trimmed"

# Output directory and files
OUTDIR="$PROJECT_DIR/03b_linear_mapping_Col0"
BAM_OUT="$OUTDIR/${SAMPLE_NAME}_linear_Col0_nuclear.sorted.bam"
FLAGSTAT_OUT="$OUTDIR/${SAMPLE_NAME}_samtools_flagstat.txt"
STATS_SUMMARY="$OUTDIR/${SAMPLE_NAME}_linear_mapping_summary.tsv"

mkdir -p "$OUTDIR"

# Verify all required input files exist before staging
for FILE in \
    "$FASTQ_DIR/${SAMPLE_NAME}_1_trimmed.fastq.gz" \
    "$FASTQ_DIR/${SAMPLE_NAME}_2_trimmed.fastq.gz" \
    "$LINEAR_REF"; do
    if [ ! -f "$FILE" ]; then
        echo "ERROR: Required file not found: $FILE"
        exit 1
    fi
done

# Fast local working directory on compute node SCRATCHDIR
WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/bwa_mapping_${SAMPLE_NAME}_Col0"
mkdir -p "$WORKDIR/tmp" "$WORKDIR/ref" "$WORKDIR/input" "$WORKDIR/out"

export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

# Cleanup function executed on exit or unexpected failure
clean_scratch() {
    echo "=== Cleaning up SCRATCHDIR ==="
    rm -rf "$WORKDIR"
}
trap clean_scratch EXIT

echo "=== 1. Staging Col-0 nuclear reference and trimmed FASTQ files to SCRATCHDIR ==="
cp "${LINEAR_REF}"* "$WORKDIR/ref/"
cp "$FASTQ_DIR/${SAMPLE_NAME}_1_trimmed.fastq.gz" "$WORKDIR/input/"
cp "$FASTQ_DIR/${SAMPLE_NAME}_2_trimmed.fastq.gz" "$WORKDIR/input/"

LOCAL_REF="$WORKDIR/ref/$(basename "$LINEAR_REF")"

# Build BWA index locally if prebuilt .bwt index was not present
if [ ! -f "${LOCAL_REF}.bwt" ]; then
    echo "=== 2. Building BWA index for $(basename "$LINEAR_REF") ==="
    bwa index "$LOCAL_REF"
else
    echo "=== 2. Using existing prebuilt BWA index ==="
fi

echo "=== 3. Running bwa mem alignment and samtools sort ($THREADS threads) ==="
LOCAL_BAM="$WORKDIR/out/${SAMPLE_NAME}_linear_Col0_nuclear.sorted.bam"

bwa mem \
    -t "$THREADS" \
    -R "@RG\tID:${SAMPLE_NAME}\tSM:${SAMPLE_NAME}\tPL:ILLUMINA" \
    "$LOCAL_REF" \
    "$WORKDIR/input/${SAMPLE_NAME}_1_trimmed.fastq.gz" \
    "$WORKDIR/input/${SAMPLE_NAME}_2_trimmed.fastq.gz" \
    | samtools sort -@ "$THREADS" -T "$WORKDIR/tmp/sort_tmp" -o "$LOCAL_BAM" -

samtools index -@ "$THREADS" "$LOCAL_BAM"

echo "=== 4. Copying sorted BAM and index to project output directory ==="
cp "$LOCAL_BAM" "$BAM_OUT"
cp "${LOCAL_BAM}.bai" "${BAM_OUT}.bai"

echo "=== 5. Computing standard samtools flagstat report ==="
samtools flagstat -@ "$THREADS" "$BAM_OUT" > "$FLAGSTAT_OUT"
cat "$FLAGSTAT_OUT"

echo "=== 6. Computing unified alignment metrics (Total, Mapped, MAPQ >= 30, Mean MAPQ) ==="
# Exclude secondary (0x100) and supplementary (0x800) alignments (-F 2304) for 1:1 read parity
samtools view -F 2304 "$BAM_OUT" | awk -v out="$STATS_SUMMARY" '
BEGIN {
    total = 0; mapped = 0; mapq30 = 0; mapq_sum = 0; perfect = 0
}
{
    total++
    flag = $2
    mq = $5
    cigar = $6
    # Check if read is mapped (bit 0x4 is 0)
    if (int(flag / 4) % 2 == 0) {
        mapped++
        mapq_sum += mq
        if (mq >= 30) mapq30++
        # Full-length match without mismatches, indels, or clipping (equivalent to identity == 1.0)
        if (cigar ~ /^[0-9]+M$/ && $0 ~ /\tNM:i:0(\t|$)/) perfect++
    }
}
END {
    mapped_pct  = (total > 0) ? (mapped / total * 100) : 0
    mapq30_pct  = (total > 0) ? (mapq30 / total * 100) : 0
    perfect_pct = (total > 0) ? (perfect / total * 100) : 0
    mean_mapq   = (mapped > 0) ? (mapq_sum / mapped) : 0

    print "Method\tTotal_Reads\tMapped_Reads\tMapped_Pct\tMAPQ_ge_30\tMAPQ_ge_30_Pct\tMean_MAPQ\tPerfect_Matches_Pct" > out
    printf "Linear_Col0_bwa_mem\t%d\t%d\t%.2f\t%d\t%.2f\t%.2f\t%.2f\n", total, mapped, mapped_pct, mapq30, mapq30_pct, mean_mapq, perfect_pct >> out
}'

cat "$STATS_SUMMARY"
echo "=== Linear mapping completed successfully. Output: $BAM_OUT ==="
