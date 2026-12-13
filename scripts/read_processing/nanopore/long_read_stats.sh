#!/bin/bash
#PBS -N athal_nanopore_stats
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=04:00:00
#PBS -j oe

set -euo pipefail

THREADS=16
SAMPLE_NAME="SRR39919499"

PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
CONTAINER_DIR="$PROJECT_DIR/containers2"
OUTDIR="$PROJECT_DIR/comparison_stats_nanopore_fixed"

GAM_FILE="$PROJECT_DIR/graphaligner/${SAMPLE_NAME}.gam"
LINEAR_BAM="$PROJECT_DIR/linear_mapping_nanopore_fixed/${SAMPLE_NAME}_linear_Col0.bam"
GRAPH="$PROJECT_DIR/pangenome/athal.gbz"

mkdir -p "$OUTDIR"

module load singularity 2>/dev/null || module load apptainer 2>/dev/null || true

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/unify_nanopore_${SAMPLE_NAME}"

mkdir -p "$WORKDIR/input" "$WORKDIR/out"

trap 'rm -rf "$WORKDIR"' EXIT

# Check input files
for FILE in "$GRAPH" "$GAM_FILE" "$LINEAR_BAM"; do
    if [ ! -f "$FILE" ]; then
        echo "ERROR: Missing file: $FILE"
        exit 1
    fi
done

echo "=== 1. Copying input data to SCRATCHDIR ==="

cp "$GRAPH" "$WORKDIR/input/"
cp "$GAM_FILE" "$WORKDIR/input/"
cp "$LINEAR_BAM" "$WORKDIR/input/"

echo "=== 2. Surjecting pangenome GAM to BAM ==="

source "$PROJECT_DIR/.venv/bin/activate"

vg surject -x "$WORKDIR/input/athal.gbz" -b -t "$THREADS" \
    "$WORKDIR/input/${SAMPLE_NAME}.gam" \
    > "$WORKDIR/out/${SAMPLE_NAME}_pangenome_surjected.bam"


# 3. Calculate mapping metrics

calc_bam_metrics() {

    local BAM_FILE=$1
    local LABEL=$2

    singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/samtools.sif" \
        samtools view -@ "$THREADS" -F 2304 "$BAM_FILE" | \

    awk -v lbl="$LABEL" '
    BEGIN {
        tot=0;
        map=0;
        mq_sum=0;
        mq60=0;
        mq30=0;
        mq0=0;
        perf=0;
    }

    {
        tot++;

        if (and($2, 4) == 0) {

            map++;

            mq_sum += $5;

            if ($5 == 60) mq60++;
            if ($5 >= 30) mq30++;
            if ($5 == 0) mq0++;

            if ($6 !~ /[IDSH]/ && $0 ~ /\tNM:i:0(\t|$)/)
                perf++;
        }
    }

    END {

        printf "=== %s ===\n", lbl;

        printf "Total primary reads: %d\n", tot;

        printf "Aligned: %d (%.2f%%)\n",
            map, (tot ? map/tot*100 : 0);

        printf "Perfect (0 mismatches/indels/clips): %d (%.2f%%)\n",
            perf, (tot ? perf/tot*100 : 0);

        printf "Mean MAPQ (aligned): %.2f\n",
            (map ? mq_sum/map : 0);

        printf "MAPQ == 60: %d (%.2f%% total | %.2f%% aligned)\n",
            mq60,
            (tot ? mq60/tot*100 : 0),
            (map ? mq60/map*100 : 0);

        printf "MAPQ >= 30: %d (%.2f%% total | %.2f%% aligned)\n",
            mq30,
            (tot ? mq30/tot*100 : 0),
            (map ? mq30/map*100 : 0);

        printf "MAPQ == 0: %d (%.2f%% total | %.2f%% aligned)\n\n",
            mq0,
            (tot ? mq0/tot*100 : 0),
            (map ? mq0/map*100 : 0);
    }'
}


echo "=== 4. Calculating mapping statistics ==="

calc_bam_metrics \
    "$WORKDIR/out/${SAMPLE_NAME}_pangenome_surjected.bam" \
    "PANGENOME (GraphAligner)" \
    > "$WORKDIR/out/${SAMPLE_NAME}_nanopore_comparison.txt"

calc_bam_metrics \
    "$WORKDIR/input/${SAMPLE_NAME}_linear_Col0.bam" \
    "LINEAR (BWA-MEM)" \
    >> "$WORKDIR/out/${SAMPLE_NAME}_nanopore_comparison.txt"


echo "=== 5. Copying results ==="

cp "$WORKDIR/out/${SAMPLE_NAME}_nanopore_comparison.txt" "$OUTDIR/"

echo "=== DONE ==="
echo "Results saved to:"
echo "$OUTDIR/${SAMPLE_NAME}_nanopore_comparison.txt"
