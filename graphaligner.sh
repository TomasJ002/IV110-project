#!/bin/bash
#PBS -N graphaligner
#PBS -l select=1:ncpus=16:mem=128gb:scratch_local=300gb
#PBS -l walltime=24:00:00
#PBS -j oe

set -euo pipefail

THREADS=16
SAMPLE_NAME="SRR39919499"

PANGENOME_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt/pangenome"
READS_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt/sekvence/filtlong2"

OUTDIR="$PBS_O_WORKDIR/graphaligner2"
mkdir -p "$OUTDIR"

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/graphaligner_${SAMPLE_NAME}"
mkdir -p "$WORKDIR/input" "$WORKDIR/out"

module add mambaforge

eval "$(conda shell.bash hook)"

conda activate /storage/plzen1/home/pavlinap/.conda/envs/graphaligner

which GraphAligner
GraphAligner --version
cp "$PANGENOME_DIR/athal.gfa.gz" "$WORKDIR/input/"
cp "$READS_DIR/SRR39919499_filtered.fastq.gz" "$WORKDIR/input/"

cd "$WORKDIR/input"

gunzip athal.gfa.gz

cd "$WORKDIR"

GraphAligner \
    -g input/athal.gfa \
    -f input/SRR39919499_filtered.fastq.gz \
    -x vg \
    -t "$THREADS" \
    -a out/${SAMPLE_NAME}.gam

cp out/${SAMPLE_NAME}.gam "$OUTDIR/"

clean_scratch
