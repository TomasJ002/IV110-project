#!/bin/bash
#PBS -N 03_fastqc_trimmed
#PBS -l select=1:ncpus=8:mem=16gb
#PBS -l walltime=02:00:00
#PBS -j oe

set -euo pipefail

# Prechod do podadresára s vyčistenými dátami
cd "$PBS_O_WORKDIR/trimmed_fastq"

# Načítanie systémových modulov MetaCentra
module load fastqc || true
module load multiqc || module load python36-modules-gcc || true
export LC_ALL=C.UTF-8
export LANG=C.UTF-8

# Vytvorenie adresára pre výstupy vnútri trimmed_fastq/
mkdir -p qc_trimmed

# 1. Spustenie FastQC na vyčistené *.fastq.gz súbory
fastqc -t 8 *.fastq.gz -o qc_trimmed

# 2. Spustenie MultiQC nad novými výsledkami
multiqc qc_trimmed -o qc_trimmed

echo "=== Post-trimming QC completed successfully ==="
