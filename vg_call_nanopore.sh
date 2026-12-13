#!/bin/bash
#PBS -N vg_variantcall
#PBS -l select=1:ncpus=16:mem=128gb:scratch_local=100gb
#PBS -l walltime=24:00:00
#PBS -j oe

set -euo pipefail

PROJECT="/storage/plzen1/home/pavlinap/tymovy_projekt"

OUTDIR="$PBS_O_WORKDIR/vg_variantcall_nanopore2"
mkdir -p "$OUTDIR"

source "$PROJECT/.venv/bin/activate"

cd "$SCRATCHDIR"

cp "$PROJECT/pangenome/athal.gbz" .
cp "$PROJECT/graphaligner/SRR39919499.gam" .

vg pack \
    -x athal.gbz \
    -g SRR39919499.gam \
    -Q 5 \
    -t 16 \
    -o SRR39919499.pack

vg call \
    athal.gbz \
    -k SRR39919499.pack \
    -s SRR39919499 \
    > SRR39919499.vcf

cp SRR39919499.pack "$OUTDIR/"
cp SRR39919499.vcf "$OUTDIR/"

clean_scratch
