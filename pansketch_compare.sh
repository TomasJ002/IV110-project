#!/bin/bash
#PBS -N athal_pansketch
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=08:00:00
#PBS -j oe
#
# Alignment-free comparison of the pangenome graphs with pansketch
# (MinHash sketches of graph sequence; https://gitlab.fi.muni.cz/xbartek1/pansketch,
# Filip's diploma thesis). Answers questions the variant counts cannot:
#
#   1. MC full vs PGGB: do the two tools store the same sequence (nothing lost)?
#   2. MC clipped vs full / PGGB: what did clipping remove, in k-mers?
#   3. The 8 reference-choice graphs: is the sequence content independent of the
#      reference, and is the Col0 rebuild (pangenome_ref_Col0) identical in content?
#
# Main measure: HaplotypePaths = the k-mers of the genomes' own paths through the graph
# (cannot invent sequence that no genome has). For the MC vs PGGB pairs all four
# sampling strategies are also run (as in the thesis cross-tool table), which shows
# how differently the two tools lay out the same sequence.
#
# Parameters are the thesis study defaults (pansketch scripts/common.sh).
#
# Run from the project folder:   qsub pansketch_compare.sh
# Anyone in the team can re-run it; only Filip can write to pansketch_compare/, so give
# your own output folder (it is created in the project folder):
#                                 qsub -v OUTDIR=pansketch_compare_$USER pansketch_compare.sh
# The binary is always pansketch_compare/bin/pansketch (no source code or Rust needed).
#
# Output: $OUTDIR (default pansketch_compare/)
#   haplotype_paths.tsv    all HaplotypePaths comparisons (pair, Jaccard, containments, ...)
#   cross_tool.csv         four strategies for MC full / MC clipped vs PGGB
#   sketches/*.sketch      one sketch per graph (JSON; reusable with `pansketch dist`)
#   sketch_times.tsv       time and memory per sketch
#   provenance.txt         binary, commit, parameters, input checksums

set -euo pipefail

cd "$PBS_O_WORKDIR" || exit 1

# === CONFIGURATION ===
THREADS=16
PARALLEL=4                 # sketches built at the same time (each is single-threaded)
OUTDIR="${OUTDIR:-pansketch_compare}"                  # override with qsub -v OUTDIR=...
[[ "$OUTDIR" == /* ]] || OUTDIR="$PBS_O_WORKDIR/$OUTDIR"
PANSKETCH="$PBS_O_WORKDIR/pansketch_compare/bin/pansketch"   # shared binary, same for everyone

# Thesis study parameters (pansketch scripts/common.sh)
K=21
SKETCH_SIZE=5000
WALK_COUNT=200
WALK_BP_LIMIT=10000
WALK_NODE_LIMIT=100000
WALK_SEED=67
WINDOW=200
HLL_PRECISION=12
FLAGS=(--k "$K" --sketch-size "$SKETCH_SIZE" --walk-count "$WALK_COUNT"
       --walk-bp-limit "$WALK_BP_LIMIT" --walk-node-safety-limit "$WALK_NODE_LIMIT"
       --walk-seed "$WALK_SEED" --variant-window-size "$WINDOW"
       --hll-precision "$HLL_PRECISION")

REFS=(Col0 Can0 Tac0 Neo6 Lerik1 Ker5 UKID93 IPPal0)

# label  -> graph (gzipped GFA, relative to the project folder)
declare -A GRAPH=(
    [MC_full]=pangenome/athal.full.gfa.gz
    [MC_clip]=pangenome/athal.gfa.gz
    [PGGB]=pangenome_pggb/athal.gfa.gz
)
for r in "${REFS[@]}"; do
    GRAPH[ref${r}_full]=pangenome_ref_$r/athal.full.gfa.gz
    GRAPH[ref${r}_clip]=pangenome_ref_$r/athal.gfa.gz
done

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/pansketch"
mkdir -p "$WORKDIR/gfa" "$WORKDIR/sk" "$WORKDIR/log" "$WORKDIR/tmp"
if ! mkdir -p "$OUTDIR/sketches" 2>/dev/null || [[ ! -w "$OUTDIR" || ! -w "$OUTDIR/sketches" ]]; then
    echo "ERROR: cannot write to $OUTDIR." >&2
    echo "       Use your own output folder:  qsub -v OUTDIR=pansketch_compare_$USER pansketch_compare.sh" >&2
    exit 1
fi
export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

# Copy results home when the job exits (also on failure); make them team-readable
save_results() {
    cp -a "$WORKDIR"/sk/*.sketch "$OUTDIR/sketches/" 2>/dev/null || true
    for f in haplotype_paths.tsv cross_tool.csv sketch_times.tsv; do
        [[ -s "$WORKDIR/$f" ]] && cp -a "$WORKDIR/$f" "$OUTDIR/"
    done
    mkdir -p "$OUTDIR/logs"
    cp -a "$WORKDIR"/log/. "$OUTDIR/logs/" 2>/dev/null || true
    chmod -R a+rX "$OUTDIR" 2>/dev/null || true
    true
}
trap save_results EXIT

echo "=== Checking binary and inputs ==="
[[ -x "$PANSKETCH" ]] || { echo "ERROR: $PANSKETCH not found" >&2; exit 1; }
"$PANSKETCH" --version
for label in "${!GRAPH[@]}"; do
    [[ -s "${GRAPH[$label]}" ]] || { echo "ERROR: missing ${GRAPH[$label]} ($label)" >&2; exit 1; }
done
TIMER=""
/usr/bin/time -v true >/dev/null 2>&1 && TIMER="/usr/bin/time -v"

{
    echo "date            $(date -Is)"
    echo "host            $(hostname)"
    echo "user            $USER"
    echo "outdir          $OUTDIR"
    echo "pansketch       $("$PANSKETCH" --version 2>&1 | head -1)"
    echo "commit          $(cat "$(dirname "$PANSKETCH")/COMMIT" 2>/dev/null || echo unknown)"
    echo "binary_sha256   $(sha256sum "$PANSKETCH" | cut -d' ' -f1)"
    echo "k $K  sketch_size $SKETCH_SIZE  walk_count $WALK_COUNT  walk_bp_limit $WALK_BP_LIMIT"
    echo "walk_node_limit $WALK_NODE_LIMIT  walk_seed $WALK_SEED  window $WINDOW  hll $HLL_PRECISION"
    for label in $(printf '%s\n' "${!GRAPH[@]}" | sort); do
        echo "graph  $label  ${GRAPH[$label]}  sha256 $(sha256sum "${GRAPH[$label]}" | cut -d' ' -f1)"
    done
} > "$OUTDIR/provenance.txt"
cat "$OUTDIR/provenance.txt"

echo "=== 1. Decompressing graphs to scratch ($(date)) ==="
for label in "${!GRAPH[@]}"; do
    echo "zcat ${GRAPH[$label]} > $WORKDIR/gfa/$label.gfa"
done | xargs -P "$THREADS" -I{} bash -c '{}'
ls -l "$WORKDIR/gfa"

echo "=== 2. HaplotypePaths sketch of every graph ($PARALLEL at a time) ($(date)) ==="
sketch_one() {
    local label=$1 t0 t1
    t0=$(date +%s)
    $TIMER "$PANSKETCH" sketch --sampling-strategy haplotype-paths "${FLAGS[@]}" \
        "$WORKDIR/gfa/$label.gfa" -o "$WORKDIR/sk/$label.sketch" \
        > "$WORKDIR/log/sketch_$label.log" 2>&1
    t1=$(date +%s)
    local rss
    rss=$(awk -F': ' '/Maximum resident set size/ {printf "%.2f", $2/1048576}' \
          "$WORKDIR/log/sketch_$label.log")
    echo -e "$label\t$((t1 - t0))\t${rss:-NA}" >> "$WORKDIR/sketch_times.raw"
    echo "done: $label ($((t1 - t0)) s)"
}
export -f sketch_one
export PANSKETCH WORKDIR TIMER
export FLAGS_STR="${FLAGS[*]}"
# FLAGS is an array; re-create it inside the subshells
printf '%s\n' "${!GRAPH[@]}" | sort | xargs -P "$PARALLEL" -I{} \
    bash -c 'FLAGS=($FLAGS_STR); sketch_one "$1"' _ {}
{ echo -e "graph\tseconds\tpeak_rss_gb"; sort "$WORKDIR/sketch_times.raw"; } > "$WORKDIR/sketch_times.tsv"
cat "$WORKDIR/sketch_times.tsv"
missing=0
for label in "${!GRAPH[@]}"; do
    if [[ ! -s "$WORKDIR/sk/$label.sketch" ]]; then
        echo "ERROR: no sketch for $label, see logs/sketch_$label.log:" >&2
        tail -n 5 "$WORKDIR/log/sketch_$label.log" >&2
        missing=1
    fi
done
(( missing == 0 )) || exit 1

echo "=== 3. HaplotypePaths comparisons ($(date)) ==="
pairs=(
    "MC_full PGGB"          # 1. same sequence in both tools?
    "MC_clip PGGB"          # 2. what clipping removed
    "MC_clip MC_full"
    "MC_full refCol0_full"  # 3. rebuild reproducibility
    "MC_clip refCol0_clip"
)
for group in full clip; do  # 3. reference choice: all pairs of the 8 reference graphs
    for ((i = 0; i < ${#REFS[@]}; i++)); do
        for ((j = i + 1; j < ${#REFS[@]}; j++)); do
            pairs+=("ref${REFS[$i]}_$group ref${REFS[$j]}_$group")
        done
    done
done

echo -e "graph_a\tgraph_b\tjaccard\tcontainment_a_in_b\tcontainment_b_in_a\tmash_distance\tdistinct_kmers_a\tdistinct_kmers_b" \
    > "$WORKDIR/haplotype_paths.tsv"
for p in "${pairs[@]}"; do
    read -r a b <<< "$p"
    "$PANSKETCH" dist "$WORKDIR/sk/$a.sketch" "$WORKDIR/sk/$b.sketch" \
        --csv-out "$WORKDIR/tmp/pair.csv" > /dev/null 2>> "$WORKDIR/log/dist.log"
    tail -n +2 "$WORKDIR/tmp/pair.csv" | awk -F, -v a="$a" -v b="$b" \
        'BEGIN{OFS="\t"} {print a, b, $4, $5, $6, $7, $9, $10}' >> "$WORKDIR/haplotype_paths.tsv"
done
column -t "$WORKDIR/haplotype_paths.tsv" | sed -n 1,8p

echo "=== 4. All four strategies: MC vs PGGB (thesis cross-tool table) ($(date)) ==="
: > "$WORKDIR/cross_tool.csv"
for a in MC_full MC_clip; do
    $TIMER "$PANSKETCH" dist-all "$WORKDIR/gfa/$a.gfa" "$WORKDIR/gfa/PGGB.gfa" "${FLAGS[@]}" \
        --csv-out "$WORKDIR/tmp/all.csv" > "$WORKDIR/log/dist_all_${a}_PGGB.log" 2>&1
    if [[ ! -s "$WORKDIR/cross_tool.csv" ]]; then
        head -n 1 "$WORKDIR/tmp/all.csv" | sed 's/^/graph_a,graph_b,/' > "$WORKDIR/cross_tool.csv"
    fi
    tail -n +2 "$WORKDIR/tmp/all.csv" | sed "s/^/$a,PGGB,/" >> "$WORKDIR/cross_tool.csv"
done
column -s, -t "$WORKDIR/cross_tool.csv" | cut -c1-150

echo "=== Finished ($(date)) ==="
