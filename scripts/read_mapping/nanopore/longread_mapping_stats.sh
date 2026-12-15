#!/bin/bash
#PBS -N athal_nanopore_stats
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=12:00:00
#PBS -j oe

set -euo pipefail

THREADS=16
SAMPLE_NAME="SRR39919499"

PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
OUTDIR="$PROJECT_DIR/comparison_stats_nanopore"

GAM_FILE="$PROJECT_DIR/graphaligner/${SAMPLE_NAME}.gam"
LINEAR_BAM="$PROJECT_DIR/linear_mapping_nanopore_fixed/${SAMPLE_NAME}_linear_Col0.bam"
GRAPH="$PROJECT_DIR/pangenome/athal.gbz"
READS="$PROJECT_DIR/sekvence/filtlong2/${SAMPLE_NAME}_filtered.fastq.gz"

mkdir -p "$OUTDIR"

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/unify_nanopore_${SAMPLE_NAME}"
mkdir -p "$WORKDIR/input" "$WORKDIR/out"

trap 'clean_scratch' EXIT

# ==================================================
# 1. LOAD SOFTWARE
# ==================================================

echo "=========================================="
echo "CHECKING SOFTWARE"
echo "=========================================="

source "$PROJECT_DIR/.venv/bin/activate"

module load samtools

which vg
which samtools

vg version
samtools --version

# ==================================================
# 2. CHECK INPUT FILES
# ==================================================

for FILE in "$GRAPH" "$GAM_FILE" "$LINEAR_BAM" "$READS"; do
    if [[ ! -f "$FILE" ]]; then
        echo "ERROR: Missing file: $FILE"
        exit 1
    fi
done

# ==================================================
# 3. COPY INPUT DATA TO SCRATCH
# ==================================================

echo "=========================================="
echo "COPYING INPUT DATA"
echo "=========================================="

cp "$GRAPH" "$WORKDIR/input/"
cp "$GAM_FILE" "$WORKDIR/input/"
cp "$LINEAR_BAM" "$WORKDIR/input/"

# ==================================================
# 4. COUNT TOTAL READS
# ==================================================

echo "=========================================="
echo "COUNTING TOTAL READS"
echo "=========================================="

TOTAL_READS=$(gzip -cd "$READS" | awk 'END {print int(NR/4)}')

echo "Total reads in FASTQ: $TOTAL_READS"

# ==================================================
# 5. SURJECT GAM TO BAM
# ==================================================

echo "=========================================="
echo "SURJECTING PANGENOME GAM TO BAM"
echo "=========================================="

vg surject \
    -x "$WORKDIR/input/athal.gbz" \
    -D long \
    -b \
    -t "$THREADS" \
    "$WORKDIR/input/${SAMPLE_NAME}.gam" \
    > "$WORKDIR/out/${SAMPLE_NAME}_pangenome_surjected.bam"

# Check BAM
samtools quickcheck \
    "$WORKDIR/out/${SAMPLE_NAME}_pangenome_surjected.bam"

echo "Surjection completed."

# ==================================================
# 6. CHECK NUMBER OF UNIQUE READS
# ==================================================

echo "=========================================="
echo "CHECKING UNIQUE READS"
echo "=========================================="

PANGENOME_UNIQUE=$(
    samtools view -F 2308 "$WORKDIR/out/${SAMPLE_NAME}_pangenome_surjected.bam" |
    cut -f1 |
    sort -u |
    wc -l
)

LINEAR_UNIQUE=$(
    samtools view -F 2308 "$WORKDIR/input/${SAMPLE_NAME}_linear_Col0.bam" |
    cut -f1 |
    sort -u |
    wc -l
)

echo "Unique pangenome reads: $PANGENOME_UNIQUE"
echo "Unique linear reads: $LINEAR_UNIQUE"
echo "Total FASTQ reads: $TOTAL_READS"

# ==================================================
# 7. CALCULATE MAPPING STATISTICS
# ==================================================

calc_bam_metrics() {

    local BAM_FILE=$1
    local LABEL=$2
    local TOTAL_READS=$3

    echo "Processing: $LABEL" >&2

    samtools view -F 2308 "$BAM_FILE" |

    awk -v lbl="$LABEL" -v total="$TOTAL_READS" '

    BEGIN {
        OFS="\t"
    }

    {
        name=$1
        mapq=$5
        cigar=$6

        # Perfect alignment:
        # no insertions, deletions, clipping
        # and zero mismatches (NM:i:0)

        perfect = 0

        if (cigar !~ /[IDSH]/ && $0 ~ /\tNM:i:0(\t|$)/)
            perfect = 1

        # Count each read only once.
        # Keep alignment with highest MAPQ.

        if (!(name in seen) || mapq > best_mapq[name]) {

            seen[name]=1
            best_mapq[name]=mapq
            best_perfect[name]=perfect

        } else if (mapq == best_mapq[name] && perfect) {

            best_perfect[name]=1
        }
    }

    END {

        aligned=0
        mq_sum=0
        mq60=0
        mq30=0
        mq0=0
        perf=0

        for (name in seen) {

            aligned++

            mq=best_mapq[name]

            mq_sum+=mq

            if (mq == 60) mq60++
            if (mq >= 30) mq30++
            if (mq == 0) mq0++

            if (best_perfect[name]) perf++
        }

        mean=aligned ? mq_sum/aligned : 0

        printf "=== %s ===\n", lbl

        printf "Total reads: %d\n", total

        printf "Total aligned reads: %d (%.2f%%)\n",
            aligned, total ? aligned/total*100 : 0

        printf "Perfect gapless matches: %d (%.2f%%)\n",
            perf, total ? perf/total*100 : 0

        printf "Mean MAPQ: %.2f\n", mean

        printf "MAPQ == 60: %d (%.2f%% total | %.2f%% aligned)\n",
            mq60,
            total ? mq60/total*100 : 0,
            aligned ? mq60/aligned*100 : 0

        printf "MAPQ >= 30: %d (%.2f%% total | %.2f%% aligned)\n",
            mq30,
            total ? mq30/total*100 : 0,
            aligned ? mq30/aligned*100 : 0

        printf "MAPQ == 0: %d (%.2f%% total | %.2f%% aligned)\n\n",
            mq0,
            total ? mq0/total*100 : 0,
            aligned ? mq0/aligned*100 : 0
    }'
}

# ==================================================
# 8. PANGENOME STATISTICS
# ==================================================

echo "=========================================="
echo "PANGENOME STATISTICS"
echo "=========================================="

calc_bam_metrics \
    "$WORKDIR/out/${SAMPLE_NAME}_pangenome_surjected.bam" \
    "PANGENOME (GraphAligner)" \
    "$TOTAL_READS" \
    > "$WORKDIR/out/${SAMPLE_NAME}_nanopore_comparison.txt"

# ==================================================
# 9. LINEAR STATISTICS
# ==================================================

echo "=========================================="
echo "LINEAR STATISTICS"
echo "=========================================="

calc_bam_metrics \
    "$WORKDIR/input/${SAMPLE_NAME}_linear_Col0.bam" \
    "LINEAR (BWA-MEM)" \
    "$TOTAL_READS" \
    >> "$WORKDIR/out/${SAMPLE_NAME}_nanopore_comparison.txt"

# ==================================================
# 10. COPY RESULTS
# ==================================================

echo "=========================================="
echo "FINAL RESULTS"
echo "=========================================="

cp \
    "$WORKDIR/out/${SAMPLE_NAME}_nanopore_comparison.txt" \
    "$OUTDIR/"

cat "$OUTDIR/${SAMPLE_NAME}_nanopore_comparison.txt"

echo ""
echo "Results saved to:"
echo "$OUTDIR/${SAMPLE_NAME}_nanopore_comparison.txt"

echo "=========================================="
echo "JOB FINISHED"
echo "=========================================="