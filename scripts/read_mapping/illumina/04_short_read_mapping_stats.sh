#!/bin/bash
#PBS -N 04_short_read_mapping_stats
#PBS -l select=1:ncpus=8:mem=32gb:scratch_local=100gb
#PBS -l walltime=04:00:00
#PBS -j oe

set -euo pipefail

# === ACTIVATE SHARED TEAM ENVIRONMENTS (Cactus vg + .venv + reads_runtime) ===
PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
export PATH="$PROJECT_DIR/tools/cactus-bin-v3.3.0/bin:$PROJECT_DIR/.venv/bin:$PROJECT_DIR/tools/reads_runtime/bin:$PATH"

# Verify required tools are executable
for TOOL in vg samtools python3 awk; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: '$TOOL' is not executable in PATH"
        exit 1
    fi
done

echo "Using vg:       $(which vg)"
echo "Using samtools: $(which samtools)"

# === CONFIGURATION ===
THREADS=8
export OMP_NUM_THREADS=$THREADS

SAMPLE_NAME="SRR33482131"

# Input alignments and reference graph from steps 03a and 03b
GAM_IN="$PROJECT_DIR/03a_pangenome_mapping_Col0/${SAMPLE_NAME}.gam"
PANGENOME_GBZ="$PROJECT_DIR/pangenome_ref_Col0/athal.gbz"
BAM_IN="$PROJECT_DIR/03b_linear_mapping_Col0/${SAMPLE_NAME}_linear_Col0_nuclear.sorted.bam"

# Output directory and summary files
OUTDIR="$PROJECT_DIR/04_short_read_mapping_stats"
COMPARISON_TSV="$OUTDIR/${SAMPLE_NAME}_unified_mapping_comparison.tsv"
MAPQ_DIST_TSV="$OUTDIR/${SAMPLE_NAME}_mapq_distribution.tsv"
LINEAR_CHR_COV="$OUTDIR/${SAMPLE_NAME}_linear_per_chromosome_coverage.tsv"
VG_STATS_OUT="$OUTDIR/${SAMPLE_NAME}_pangenome_vg_stats.txt"
FLAGSTAT_OUT="$OUTDIR/${SAMPLE_NAME}_linear_samtools_flagstat.txt"

mkdir -p "$OUTDIR"

# Verify all required input files exist before staging
for FILE in "$GAM_IN" "$PANGENOME_GBZ" "$BAM_IN" "${BAM_IN}.bai"; do
    if [ ! -f "$FILE" ]; then
        echo "ERROR: Required input file not found: $FILE"
        exit 1
    fi
done

# Fast local working directory on compute node SCRATCHDIR
WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/mapping_stats_${SAMPLE_NAME}"
mkdir -p "$WORKDIR/input" "$WORKDIR/out"

clean_scratch() {
    echo "=== Cleaning up SCRATCHDIR ==="
    rm -rf "$WORKDIR"
}
trap clean_scratch EXIT

echo "=== 1. Staging GAM, GBZ, and BAM files to SCRATCHDIR ==="
cp "$GAM_IN" "$WORKDIR/input/"
cp "$PANGENOME_GBZ" "$WORKDIR/input/"
cp "$BAM_IN" "${BAM_IN}.bai" "$WORKDIR/input/"

LOCAL_GAM="$WORKDIR/input/$(basename "$GAM_IN")"
LOCAL_GBZ="$WORKDIR/input/$(basename "$PANGENOME_GBZ")"
LOCAL_BAM="$WORKDIR/input/$(basename "$BAM_IN")"

# Initialize output headers
echo -e "Method\tTotal_Reads\tMapped_Reads\tMapped_Pct\tUnmapped_Reads\tMAPQ_ge_30\tMAPQ_ge_30_Pct\tMAPQ_ge_20\tMAPQ_ge_20_Pct\tMAPQ_0\tMAPQ_0_Pct\tMean_MAPQ\tPerfect_Matches\tPerfect_Matches_Pct\tMean_Depth" > "$COMPARISON_TSV"
echo -e "Method\tMAPQ\tRead_Count\tPct_of_Mapped" > "$MAPQ_DIST_TSV"

# ==============================================================================
# 2. PANGENOME ALIGNMENT METRICS (vg stats, vg depth, vg view -aj)
# ==============================================================================
echo "=== 2. Computing pangenome alignment and coverage metrics ==="
vg stats -a "$LOCAL_GAM" > "$VG_STATS_OUT"
cat "$VG_STATS_OUT"

# Estimate mean graph sequencing depth using vg depth
PANGENOME_DEPTH=$(vg depth -g "$LOCAL_GAM" "$LOCAL_GBZ" 2>/dev/null | awk '{printf "%.2f", $1}' || echo "NA")
if [ -z "$PANGENOME_DEPTH" ]; then
    PANGENOME_DEPTH="NA"
fi

# Parse GAM alignments for exact 1:1 read metrics and MAPQ distribution (0..60)
vg view -aj "$LOCAL_GAM" | python3 -c '
import sys, json

comp_tsv = sys.argv[1]
dist_tsv = sys.argv[2]
mean_depth = sys.argv[3]

total = mapped = unmapped = 0
mapq30 = mapq20 = mapq0 = mapq_sum = perfect = 0
hist = {q: 0 for q in range(61)}

for line in sys.stdin:
    aln = json.loads(line)
    total += 1
    path = aln.get("path")
    if path and path.get("mapping"):
        mapped += 1
        mq = int(aln.get("mapping_quality", 0))
        mq_capped = min(max(mq, 0), 60)
        hist[mq_capped] += 1
        mapq_sum += mq
        if mq >= 30:
            mapq30 += 1
        if mq >= 20:
            mapq20 += 1
        if mq == 0:
            mapq0 += 1
        if aln.get("identity", 0.0) == 1.0:
            perfect += 1
    else:
        unmapped += 1

mapped_pct  = (mapped / total * 100) if total else 0.0
mapq30_pct  = (mapq30 / total * 100) if total else 0.0
mapq20_pct  = (mapq20 / total * 100) if total else 0.0
mapq0_pct   = (mapq0 / total * 100) if total else 0.0
perfect_pct = (perfect / total * 100) if total else 0.0
mean_mapq   = (mapq_sum / mapped) if mapped else 0.0

with open(comp_tsv, "a") as out:
    out.write(
        f"Pangenome_Col0_vg_giraffe\t{total}\t{mapped}\t{mapped_pct:.2f}\t{unmapped}\t"
        f"{mapq30}\t{mapq30_pct:.2f}\t{mapq20}\t{mapq20_pct:.2f}\t{mapq0}\t{mapq0_pct:.2f}\t"
        f"{mean_mapq:.2f}\t{perfect}\t{perfect_pct:.2f}\t{mean_depth}\n"
    )

with open(dist_tsv, "a") as dist:
    for q in range(61):
        pct = (hist[q] / mapped * 100) if mapped else 0.0
        dist.write(f"Pangenome_Col0_vg_giraffe\t{q}\t{hist[q]}\t{pct:.4f}\n")
' "$COMPARISON_TSV" "$MAPQ_DIST_TSV" "$PANGENOME_DEPTH"

# ==============================================================================
# 3. LINEAR ALIGNMENT METRICS (samtools flagstat, coverage, primary BAM view)
# ==============================================================================
echo "=== 3. Computing linear alignment and coverage metrics ==="
samtools flagstat -@ "$THREADS" "$LOCAL_BAM" > "$FLAGSTAT_OUT"
cat "$FLAGSTAT_OUT"

# Per-chromosome depth and breadth of coverage
samtools coverage "$LOCAL_BAM" > "$LINEAR_CHR_COV"
cat "$LINEAR_CHR_COV"

# Compute length-weighted genome-wide mean depth across nuclear chromosomes
LINEAR_DEPTH=$(awk 'NR > 1 {len = $3 - $2 + 1; tot_len += len; depth_bases += $7 * len} END {if (tot_len > 0) printf "%.2f", depth_bases / tot_len; else print "0.00"}' "$LINEAR_CHR_COV")

# Parse primary alignments (-F 2304 excludes secondary 0x100 and supplementary 0x800)
samtools view -F 2304 "$LOCAL_BAM" | awk \
    -v comp_tsv="$COMPARISON_TSV" \
    -v dist_tsv="$MAPQ_DIST_TSV" \
    -v mean_depth="$LINEAR_DEPTH" '
BEGIN {
    total = 0; mapped = 0; unmapped = 0
    mapq30 = 0; mapq20 = 0; mapq0 = 0; mapq_sum = 0; perfect = 0
    for (q = 0; q <= 60; q++) hist[q] = 0
}
{
    total++
    flag = $2
    mq = $5 + 0
    cigar = $6

    # Check if read is mapped (bit 0x4 is 0)
    if (int(flag / 4) % 2 == 0) {
        mapped++
        mq_capped = (mq > 60) ? 60 : ((mq < 0) ? 0 : mq)
        hist[mq_capped]++
        mapq_sum += mq
        if (mq >= 30) mapq30++
        if (mq >= 20) mapq20++
        if (mq == 0)  mapq0++
        # Full-length match without mismatches, indels, or clipping
        if (cigar ~ /^[0-9]+M$/ && $0 ~ /\tNM:i:0(\t|$)/) perfect++
    } else {
        unmapped++
    }
}
END {
    mapped_pct  = (total > 0) ? (mapped / total * 100) : 0
    mapq30_pct  = (total > 0) ? (mapq30 / total * 100) : 0
    mapq20_pct  = (total > 0) ? (mapq20 / total * 100) : 0
    mapq0_pct   = (total > 0) ? (mapq0 / total * 100) : 0
    perfect_pct = (total > 0) ? (perfect / total * 100) : 0
    mean_mapq   = (mapped > 0) ? (mapq_sum / mapped) : 0

    printf "Linear_Col0_bwa_mem\t%d\t%d\t%.2f\t%d\t%d\t%.2f\t%d\t%.2f\t%d\t%.2f\t%.2f\t%d\t%.2f\t%s\n",
        total, mapped, mapped_pct, unmapped,
        mapq30, mapq30_pct, mapq20, mapq20_pct, mapq0, mapq0_pct,
        mean_mapq, perfect, perfect_pct, mean_depth >> comp_tsv

    for (q = 0; q <= 60; q++) {
        pct = (mapped > 0) ? (hist[q] / mapped * 100) : 0
        printf "Linear_Col0_bwa_mem\t%d\t%d\t%.4f\n", q, hist[q], pct >> dist_tsv
    }
}'

# ==============================================================================
# 4. FINAL UNIFIED COMPARISON SUMMARY
# ==============================================================================
echo "================================================================================"
echo "=== Unified Mapping Comparison Summary (SRR33482131: Pangenome vs. Linear) ==="
echo "================================================================================"
column -t -s $'\t' "$COMPARISON_TSV" || cat "$COMPARISON_TSV"
echo "=== Statistics completed successfully. Results saved in: $OUTDIR ==="
