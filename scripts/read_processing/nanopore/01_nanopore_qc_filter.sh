#!/bin/bash
#PBS -N 01_nanopore_qc_filter
#PBS -l select=1:ncpus=8:mem=32gb
#PBS -l walltime=02:00:00
#PBS -j oe

set -euo pipefail

cd "$PBS_O_WORKDIR"

export LC_ALL=C.UTF-8
export LANG=C.UTF-8

module load singularity || module load apptainer || true

# Zadaj názov tvojho overeného / plne funkčného FASTQ súboru
INPUT_FASTQ="SRR39919499_1.fastq.gz"

mkdir -p qc_raw

echo "=== Spustam NanoPlot 1.48.0 cez TAFFISH image ==="
singularity exec nanoplot_taffish.sif NanoPlot \
    --fastq "$INPUT_FASTQ" \
    --threads 8 \
    --outdir qc_raw \
    --prefix raw_

echo "=== QC dokončené ==="
