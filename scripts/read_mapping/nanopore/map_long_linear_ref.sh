#!/bin/bash
#PBS -N nanopore_minimap2
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=12:00:00
#PBS -j oe

set -euo pipefail

THREADS=16
SAMPLE_NAME="SRR39919499"

PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"

READS_DIR="$PROJECT_DIR/sekvence/filtlong2"
CONTAINER_DIR="$PROJECT_DIR/containers2"
OUTDIR="$PROJECT_DIR/linear_mapping_nanopore_fixed"

REF_FASTA="$PROJECT_DIR/Col0_nuclear.fna"

mkdir -p "$CONTAINER_DIR" "$OUTDIR"

module load singularity 2>/dev/null || module load apptainer 2>/dev/null || true

[ -f "$CONTAINER_DIR/minimap2.sif" ] || \
    singularity pull "$CONTAINER_DIR/minimap2.sif" \
    docker://quay.io/biocontainers/minimap2:2.28--he4a0461_3

[ -f "$CONTAINER_DIR/samtools.sif" ] || \
    singularity pull "$CONTAINER_DIR/samtools.sif" \
    docker://quay.io/biocontainers/samtools:1.19.2--h50ea8bc_1

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/minimap2_${SAMPLE_NAME}"

mkdir -p "$WORKDIR/tmp" "$WORKDIR/input" "$WORKDIR/out"

export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

clean_scratch() {
    rm -rf "$WORKDIR"
}
trap clean_scratch EXIT

echo "=== Copying data ==="

cp "$REF_FASTA" "$WORKDIR/input/Col0.fa"
cp "$READS_DIR/${SAMPLE_NAME}_filtered.fastq.gz" "$WORKDIR/input/"

cd "$WORKDIR"

echo "=== Mapping ONT reads with minimap2 ==="

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/minimap2.sif" \
    minimap2 \
    -ax map-ont \
    -t "$THREADS" \
    "$WORKDIR/input/Col0.fa" \
    "$WORKDIR/input/${SAMPLE_NAME}_filtered.fastq.gz" | \
singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/samtools.sif" \
    samtools sort \
    -@ 4 \
    -m 2G \
    -o "$WORKDIR/out/${SAMPLE_NAME}_linear_Col0.bam" -

echo "=== BAM index ==="

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/samtools.sif" \
    samtools index \
    "$WORKDIR/out/${SAMPLE_NAME}_linear_Col0.bam"

echo "=== Mapping statistics ==="

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/samtools.sif" \
    samtools flagstat \
    "$WORKDIR/out/${SAMPLE_NAME}_linear_Col0.bam" \
    > "$WORKDIR/out/${SAMPLE_NAME}_linear_flagstat.txt"

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/samtools.sif" \
    samtools stats \
    "$WORKDIR/out/${SAMPLE_NAME}_linear_Col0.bam" \
    > "$WORKDIR/out/${SAMPLE_NAME}_linear_samtools_stats.txt"

echo "=== Summary ==="

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/samtools.sif" \
    samtools view -@ "$THREADS" -F 2304 "$WORKDIR/out/${SAMPLE_NAME}_linear_Col0.bam" | \
    awk 'BEGIN {tot=0; mapped=0; mapq_sum=0; mq60=0; mq30=0}
    {
        tot++;
        if (and($2, 4) == 0) {
            mapped++;
            mapq_sum += $5;
            if ($5 == 60) mq60++;
            if ($5 >= 30) mq30++;
        }
    }
    END {
        printf "Total reads: %d\n", tot;
        printf "Total aligned: %d (%.2f%%)\n", mapped, (mapped/tot)*100;
        printf "Mean MAPQ (mapped reads): %.2f\n", mapq_sum/mapped;
        printf "Reads with MAPQ == 60: %d (%.2f%% of mapped)\n", mq60, (mq60/mapped)*100;
        printf "Reads with MAPQ >= 30: %d (%.2f%% of mapped)\n", mq30, (mq30/mapped)*100;
    }' > "$WORKDIR/out/${SAMPLE_NAME}_linear_summary.txt"

echo "=== Copying results ==="

cp "$WORKDIR/out/${SAMPLE_NAME}_linear_Col0.bam"* "$OUTDIR/"
cp "$WORKDIR/out/${SAMPLE_NAME}_linear_"*.txt "$OUTDIR/"
