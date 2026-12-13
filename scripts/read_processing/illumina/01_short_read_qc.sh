#!/bin/bash
#PBS -N 01_short_read_qc
#PBS -l select=1:ncpus=8:mem=8gb
#PBS -l walltime=01:00:00
#PBS -j oe

set -euo pipefail

# === ACTIVATE SHARED TEAM ENVIRONMENT (reads_runtime) ===
PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
ENV_DIR="$PROJECT_DIR/tools/reads_runtime"
export CONDA_PREFIX="$ENV_DIR"
export PATH="$ENV_DIR/bin:$PATH"

# Verify that required QC tools exist in the environment
for TOOL in fastqc multiqc; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: '$TOOL' was not found in $ENV_DIR/bin"
        exit 1
    fi
done

echo "Using fastqc:  $(which fastqc)"
echo "Using multiqc: $(which multiqc)"

# === CONFIGURATION ===
THREADS=8
SAMPLE_NAME="SRR33482131"
OUTDIR="$PROJECT_DIR/01_short_read_qc"

# Required UTF-8 locale settings for MultiQC
export LC_ALL=C.UTF-8
export LANG=C.UTF-8

cd "$PROJECT_DIR"

# Verify that raw paired-end FASTQ files exist in the main project directory
if [ ! -f "${SAMPLE_NAME}_1.fastq.gz" ] || [ ! -f "${SAMPLE_NAME}_2.fastq.gz" ]; then
    echo "ERROR: Raw FASTQ files ${SAMPLE_NAME}_1.fastq.gz or ${SAMPLE_NAME}_2.fastq.gz not found in $PROJECT_DIR"
    exit 1
fi

mkdir -p "$OUTDIR"

# 1. Run FastQC on raw paired-end reads
echo "=== 1. Running FastQC on ${SAMPLE_NAME} ==="
fastqc -t "$THREADS" "${SAMPLE_NAME}_1.fastq.gz" "${SAMPLE_NAME}_2.fastq.gz" --outdir "$OUTDIR"

# 2. Aggregate FastQC reports with MultiQC
echo "=== 2. Running MultiQC ==="
multiqc "$OUTDIR" -o "$OUTDIR" --force

echo "=== Raw read QC completed successfully. Results saved in: $OUTDIR ==="
