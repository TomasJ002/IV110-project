#!/bin/bash
#PBS -N athal_pggb_giraffe
#PBS -l select=1:ncpus=16:mem=96gb:scratch_local=100gb
#PBS -l walltime=12:00:00
#PBS -j oe
#
# Builds vg giraffe indexes for the PGGB graph (pangenome_pggb/athal.gbz), with the
# same file names as the Minigraph-Cactus graph in pangenome/:
#   athal.dist                                         distance index
#   athal.shortread.withzip.min, athal.shortread.zipcodes   short reads (default preset)
#   athal.longread.withzip.min,  athal.longread.zipcodes    long reads (-b r10)
# so the mapping commands in pangenome/README.md work for both graphs.
#
# vg giraffe builds missing indexes itself the first time it runs with a preset, so we
# map two small test sets next to a copy of athal.gbz: 1000 Illumina read pairs
# (default preset) and 1000 ONT reads (-b r10). New index files are copied into
# pangenome_pggb/; existing files there are never overwritten (cp -n).
#
# NOTE: the PGGB graph is NOT clipped (centromeres and other repeats are kept), so it is
# harder to map to than the clipped MC graph. In this GBZ every genome, Col0 included,
# is a haplotype path (no reference path), so the indexes are fine for giraffe, but
# vg surject / BAM output in Col0 coordinates would need Col0 marked as reference.
#
# Run from the project folder:   qsub pangenome_pggb_giraffe.sh
#
# Output (new files only):
#   pangenome_pggb/athal.dist, athal.shortread.*, athal.longread.*
#   pangenome_pggb/logs/giraffe_index_test.txt   vg stats of both test sets

set -euo pipefail

cd "$PBS_O_WORKDIR" || exit 1
source "$PBS_O_WORKDIR/.venv/bin/activate"

# === CONFIGURATION ===
THREADS=16
# vg otherwise sees only 1 thread in our PBS jobs and silently ignores -t
export OMP_NUM_THREADS="$THREADS"
NAME=athal
PG="$PBS_O_WORKDIR/pangenome_pggb"
SR1="$PBS_O_WORKDIR/illumina_sekvencie/trimmed_fastq/ERR17884526_1_trimmed.fastq.gz"
SR2="$PBS_O_WORKDIR/illumina_sekvencie/trimmed_fastq/ERR17884526_2_trimmed.fastq.gz"
LR="$PBS_O_WORKDIR/sekvence/filtlong2/SRR39919499_filtered.fastq.gz"   # Col-0 ONT, filtered
N_READS=1000

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/pggb_giraffe"
mkdir -p "$WORKDIR/idx" "$WORKDIR/tmp"
export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

# Copy back new index files when the job exits (also on failure); never overwrite
save_results() {
    for f in "$WORKDIR"/idx/*; do
        [[ -f "$f" ]] || continue
        b=$(basename "$f")
        [[ "$b" == "$NAME.gbz" ]] && continue          # copy of the input
        if [[ -e "$PG/$b" ]]; then
            echo "SKIP (already exists): pangenome_pggb/$b"
        else
            cp -n "$f" "$PG/$b" && chmod a+r "$PG/$b" && echo "NEW: pangenome_pggb/$b"
        fi
    done
    if [[ -s "$WORKDIR/test_stats.txt" && ! -e "$PG/logs/giraffe_index_test.txt" ]]; then
        cp -n "$WORKDIR/test_stats.txt" "$PG/logs/giraffe_index_test.txt"
        chmod a+r "$PG/logs/giraffe_index_test.txt"
    fi
    true
}
trap save_results EXIT

echo "=== Checking tools and inputs ==="
command -v vg
vg version | head -n 1
for f in "$PG/$NAME.gbz" "$SR1" "$SR2" "$LR"; do
    [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done
if ls "$PG/$NAME.dist" "$PG"/"$NAME".*.withzip.min "$PG"/"$NAME".*.zipcodes >/dev/null 2>&1; then
    echo "Giraffe indexes already exist in pangenome_pggb/, nothing to do."
    exit 0
fi

echo "=== Copying graph to scratch ==="
cp "$PG/$NAME.gbz" "$WORKDIR/idx/"

echo "=== Test sets: first $N_READS read pairs (Illumina) and $N_READS reads (ONT) ==="
# process substitution: zcat being cut off by head does not fail the job
head -n $(( N_READS * 4 )) < <(zcat "$SR1") > "$WORKDIR/sr_1.fq"
head -n $(( N_READS * 4 )) < <(zcat "$SR2") > "$WORKDIR/sr_2.fq"
head -n $(( N_READS * 4 )) < <(zcat "$LR")  > "$WORKDIR/lr.fq"

cd "$WORKDIR"
: > test_stats.txt

echo "=== 1/2 Short reads, default preset (builds .dist + shortread indexes) ($(date)) ==="
vg giraffe -Z "idx/$NAME.gbz" -f sr_1.fq -f sr_2.fq -t "$THREADS" > sr.gam
echo "Index files now: $(ls idx | paste -sd' ' -)"
{
    echo "# PGGB graph, vg giraffe default preset, first $N_READS pairs of $(basename "$SR1" _1_trimmed.fastq.gz) (Swedish F8 line)"
    echo "# $(vg version | head -n 1)   $(date)"
    vg stats -a sr.gam
    echo
} | tee -a test_stats.txt

echo "=== 2/2 Long reads, -b r10 (builds longread indexes) ($(date)) ==="
vg giraffe -Z "idx/$NAME.gbz" -b r10 -f lr.fq -t "$THREADS" > lr.gam
echo "Index files now: $(ls idx | paste -sd' ' -)"
{
    echo "# PGGB graph, vg giraffe -b r10, first $N_READS reads of $(basename "$LR") (Col-0 ONT)"
    echo "# $(vg version | head -n 1)   $(date)"
    vg stats -a lr.gam
} | tee -a test_stats.txt

echo "=== Finished ($(date)) ==="
