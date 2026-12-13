#!/bin/bash
#PBS -N 02_short_read_trim_qc
#PBS -l select=1:ncpus=8:mem=8gb
#PBS -l walltime=01:00:00
#PBS -j oe

set -euo pipefail

# === ACTIVATE SHARED TEAM ENVIRONMENT (reads_runtime) ===
PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
ENV_DIR="$PROJECT_DIR/tools/reads_runtime"
export CONDA_PREFIX="$ENV_DIR"
export PATH="$ENV_DIR/bin:$PATH"

# Verify that all required trimming and QC tools exist in the environment
for TOOL in fastp fastqc multiqc; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: '$TOOL' was not found in $ENV_DIR/bin"
        exit 1
    fi
done

echo "Using fastp:   $(which fastp)"
echo "Using fastqc:  $(which fastqc)"
echo "Using multiqc: $(which multiqc)"

# === CONFIGURATION ===
THREADS=8
SAMPLE_NAME="SRR33482131"

R1_IN="$PROJECT_DIR/${SAMPLE_NAME}_1.fastq.gz"
R2_IN="$PROJECT_DIR/${SAMPLE_NAME}_2.fastq.gz"

OUTDIR="$PROJECT_DIR/02_short_read_trimmed"
REPORT_DIR="$OUTDIR/qc_reports"

R1_OUT="$OUTDIR/${SAMPLE_NAME}_1_trimmed.fastq.gz"
R2_OUT="$OUTDIR/${SAMPLE_NAME}_2_trimmed.fastq.gz"

# Required UTF-8 locale settings for MultiQC
export LC_ALL=C.UTF-8
export LANG=C.UTF-8

# Verify that raw input paired-end FASTQ files exist
if [ ! -f "$R1_IN" ] || [ ! -f "$R2_IN" ]; then
    echo "ERROR: Input paired-end FASTQ files not found: $R1_IN or $R2_IN"
    exit 1
fi

mkdir -p "$OUTDIR" "$REPORT_DIR"

# 1. Perform adapter removal and quality trimming using fastp
echo "=== 1. Running fastp trimming for sample: $SAMPLE_NAME ==="
fastp \
    --in1 "$R1_IN" \
    --in2 "$R2_IN" \
    --out1 "$R1_OUT" \
    --out2 "$R2_OUT" \
    --detect_adapter_for_pe \
    --trim_poly_g \
    --qualified_quality_phred 20 \
    --length_required 30 \
    --thread "$THREADS" \
    --cut_tail --cut_tail_mean_quality 30 \
    --average_qual 30 \
    --html "$REPORT_DIR/${SAMPLE_NAME}_fastp.html" \
    --json "$REPORT_DIR/${SAMPLE_NAME}_fastp.json"

# 2. Run FastQC on the trimmed paired-end reads
echo "=== 2. Running post-trimming FastQC ==="
fastqc -t "$THREADS" "$R1_OUT" "$R2_OUT" --outdir "$REPORT_DIR"

# 3. Aggregate fastp and FastQC reports using MultiQC
echo "=== 3. Running MultiQC ==="
multiqc "$REPORT_DIR" -o "$REPORT_DIR" --force

echo "=== Trimming and post-trimming QC completed successfully ==="
echo "Trimmed reads: $OUTDIR"
echo "QC reports:    $REPORT_DIR"
