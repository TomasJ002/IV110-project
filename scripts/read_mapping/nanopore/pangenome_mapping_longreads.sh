#!/bin/bash
#PBS -N vg_giraffe_nanopore
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=24:00:00
#PBS -j oe

set -euo pipefail

THREADS=16
SAMPLE_NAME="SRR39919499"

PANGENOME_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt/pangenome"
READS_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt/sekvence/filtlong1"

OUTDIR="$PBS_O_WORKDIR/mapped_long_reads"
mkdir -p "$OUTDIR"

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/giraffe_mapping_${SAMPLE_NAME}"
mkdir -p "$WORKDIR/input" "$WORKDIR/out"

echo "=== 1. Kopirovanie vstupnych dat na SCRATCHDIR ==="

cp "$PANGENOME_DIR/athal.gbz" "$WORKDIR/input/"
cp "$PANGENOME_DIR/athal.dist" "$WORKDIR/input/"
cp "$PANGENOME_DIR/athal.shortread.withzip.min" "$WORKDIR/input/"
cp "$PANGENOME_DIR/athal.shortread.zipcodes" "$WORKDIR/input/"

cp "$READS_DIR/SRR39919499_filtered.fastq.gz" "$WORKDIR/input/"

echo "=== 2. Aktivacia prostredia ==="
cd "$PBS_O_WORKDIR"
if [ -d "$PBS_O_WORKDIR/.venv" ]; then
    source "$PBS_O_WORKDIR/.venv/bin/activate"
elif module avail singularity 2>/dev/null; then
    module load singularity || module load apptainer || true
fi

cd "$WORKDIR"

echo "=== 3. Spustenie vg giraffe mapovania ==="

vg giraffe \
    -Z input/athal.gbz \
    -d input/athal.dist \
    -m input/athal.shortread.withzip.min \
    -z input/athal.shortread.zipcodes \
    -b r10 \
    -f input/SRR39919499_filtered.fastq.gz \
    -t "$THREADS" \
    > out/${SAMPLE_NAME}.gam

cp out/${SAMPLE_NAME}.gam "$OUTDIR/"

clean_scratch
