#!/bin/bash
#PBS -N athal_pg_ref
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=48:00:00
#PBS -j oe
#
# Minigraph-Cactus pangenome of 8 A. thaliana accessions with a selectable
# reference (backbone) assembly.
#
# USAGE
#   1) Default reference (Col0) - same graph as pangenome.sh:
#        qsub pangenome_ref.sh
#
#   2) Pick the reference yourself (any name from the samples list below):
#        qsub -v REF=Can0 pangenome_ref.sh
#
#   3) Every assembly as reference, n runs for n assemblies:
#      a) in parallel, one job per reference (recommended):
#           qsub -J 0-7 pangenome_ref.sh
#      b) one after another in a single job (needs ~8x the walltime):
#           qsub -v REF=all -l walltime=168:00:00 pangenome_ref.sh
#
# OUTPUT
#   pangenome_ref_<REF>/   one folder per reference, same file names as
#                          pangenome/ (athal.gbz, athal.dist, athal.min,
#                          athal.vcf.gz, athal.full.gbz, *.gfa.gz, logs/)

set -euo pipefail

cd "$PBS_O_WORKDIR" || exit 1
source "$PBS_O_WORKDIR/.venv/bin/activate"

# === CONFIGURATION ===
THREADS=16
MAXMEM=60G                 # keep a bit below the 64 GB requested from PBS
DEFAULT_REF=Col0
NAME=athal                 # prefix for output files (same as pangenome.sh)
JOBTAG="${PBS_JOBID%%.*}${PBS_ARRAY_INDEX:+_$PBS_ARRAY_INDEX}"
WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/athal_pg_${JOBTAG}"

mkdir -p "$WORKDIR/tmp" "$WORKDIR/genomes" "$WORKDIR/prep_logs"
export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

# Sample names: letters/digits only (used as genome names inside the graph).
# The order matters for job arrays: index 0 = Col0, 1 = Can0, ... 7 = IPPal0.
samples=(
    Col0
    Can0
    Tac0
    Neo6
    Lerik1
    Ker5
    UKID93
    IPPal0
)

files=(
    GCF_000001735.4_TAIR10.1_genomic.fna
    GCA_964341275.1_Can0_assembly_genomic.fna
    GCA_965638285.1_Tac_0.scaffold.Chronly.fasta_genomic.fna
    GCA_977020675.1_Neo-6.scaffold.Chronly.fasta_genomic.fna
    GCA_965638305.1_Lerik1-7.scaffold.Chronly.fasta_genomic.fna
    GCA_977020625.1_KER5.scaffold.Chronly.fasta_genomic.fna
    GCA_977020595.1_UKID93.scaffold.Chronly.fasta_genomic.fna
    GCA_965638265.1_IP-Pal0.scaffold.Chronly.fasta_genomic.fna
)

# === WHICH REFERENCE(S) TO RUN ===
if [[ -n "${PBS_ARRAY_INDEX:-}" ]]; then
    # Option 3a: job array, the index picks the reference
    if (( PBS_ARRAY_INDEX < 0 || PBS_ARRAY_INDEX >= ${#samples[@]} )); then
        echo "ERROR: array index $PBS_ARRAY_INDEX out of range 0-$(( ${#samples[@]} - 1 ))" >&2
        exit 1
    fi
    refs=("${samples[$PBS_ARRAY_INDEX]}")
elif [[ "${REF:-}" == "all" ]]; then
    # Option 3b: all references sequentially in this job
    refs=("${samples[@]}")
elif [[ -n "${REF:-}" ]]; then
    # Option 2: reference chosen by the caller
    if [[ ! " ${samples[*]} " == *" $REF "* ]]; then
        echo "ERROR: REF=$REF is not one of: ${samples[*]}" >&2
        exit 1
    fi
    refs=("$REF")
else
    # Option 1: default reference
    refs=("$DEFAULT_REF")
fi
echo "References to run: ${refs[*]}"

# Copy back whatever exists if the job ends unexpectedly (e.g. walltime)
CURRENT_REF=""
save_results() {
    if [[ -n "$CURRENT_REF" && -d "$WORKDIR/run_$CURRENT_REF" ]]; then
        dest="$PBS_O_WORKDIR/pangenome_ref_$CURRENT_REF"
        mkdir -p "$dest"
        cp -a "$WORKDIR/run_$CURRENT_REF/out/." "$dest/" 2>/dev/null || true
        cp -a "$WORKDIR/run_$CURRENT_REF/logs"  "$dest/" 2>/dev/null || true
    fi
}
trap save_results EXIT

echo "=== Checking tools ==="
command -v cactus-pangenome
command -v minigraph
command -v vg
vg version | head -n 1

# === PREPARE GENOMES (once per job, identical to pangenome.sh) ===
echo "=== Preparing genomes (nuclear chromosomes only, renamed to Chr1-Chr5) ==="
: > "$WORKDIR/seqfile.txt"

for i in "${!samples[@]}"; do
    sample="${samples[$i]}"
    filename="${files[$i]}"
    out="$WORKDIR/genomes/$sample.fa"

    if [[ ! -s "$PBS_O_WORKDIR/$filename" ]]; then
        echo "ERROR: Missing or empty $filename" >&2
        exit 1
    fi

    python3 - "$PBS_O_WORKDIR/$filename" "$out" "$sample" <<'EOF' > "$WORKDIR/prep_logs/$sample.kept.txt"
import sys, re

inp, out, sample = sys.argv[1:4]
MIN_LEN = 1_000_000
organelle = re.compile(r"chloroplast|plastid|mitochondri", re.I)
chrom = re.compile(r"chromosome[:\s]*([0-9]+)", re.I)

def records(path):
    header, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq)
                header, seq = line[1:], []
            else:
                seq.append(line)
    if header is not None:
        yield header, "".join(seq)

used, kept = set(), 0
with open(out, "w") as fo:
    for header, seq in records(inp):
        acc = header.split()[0]
        if organelle.search(header) or len(seq) < MIN_LEN:
            print(f"{sample}\tDROP\t{acc}\t{len(seq)}\t{header}")
            continue
        m = chrom.search(header)
        name = f"Chr{m.group(1)}" if m else acc
        if name in used:
            name = acc
        used.add(name)
        fo.write(f">{name}\n")
        for j in range(0, len(seq), 80):
            fo.write(seq[j:j+80] + "\n")
        kept += 1
        print(f"{sample}\tKEEP\t{name}\t{len(seq)}\t{header}")

if kept == 0:
    sys.exit(f"ERROR: no sequences kept for {sample}")
if kept != 5:
    print(f"WARNING: {sample} has {kept} kept sequences (expected 5)", file=sys.stderr)
EOF

    n_chr=$(grep -cE '^>Chr[1-5]$' "$out" || true)
    echo "Prepared: $sample ($n_chr of 5 chromosomes named Chr1-Chr5)"
    printf "%s\t%s\n" "$sample" "$out" >> "$WORKDIR/seqfile.txt"
done

echo "=== Seqfile ==="
cat "$WORKDIR/seqfile.txt"

# === ONE PANGENOME RUN FOR ONE REFERENCE ===
run_one() {
    local ref="$1"
    local run="$WORKDIR/run_$ref"
    local dest="$PBS_O_WORKDIR/pangenome_ref_$ref"
    CURRENT_REF="$ref"

    echo
    echo "################################################################"
    echo "=== Reference: $ref   ($(date)) ==="
    echo "################################################################"

    # The reference contigs become the coordinate system of graph and VCF,
    # so they should be named Chr1-Chr5 for readable, comparable results.
    local n_chr
    n_chr=$(grep -cE '^>Chr[1-5]$' "$WORKDIR/genomes/$ref.fa" || true)
    if [[ "$n_chr" -ne 5 ]]; then
        echo "WARNING: reference $ref has only $n_chr contigs named Chr1-Chr5;" \
             "VCF/graph coordinates will use its original contig names." >&2
    fi

    rm -rf "$run"
    mkdir -p "$run/out" "$run/logs"
    cp "$WORKDIR"/prep_logs/*.kept.txt "$run/logs/"
    cp "$WORKDIR/seqfile.txt" "$run/out/"

    cactus-pangenome "$run/js" "$WORKDIR/seqfile.txt" \
        --outDir "$run/out" \
        --outName "$NAME" \
        --reference "$ref" \
        --gbz clip full \
        --gfa clip full \
        --giraffe clip \
        --vcf \
        --maxCores "$THREADS" \
        --maxMemory "$MAXMEM" \
        --binariesMode local \
        --logFile "$run/logs/cactus-pangenome.log" || return 1

    echo "=== Graph summary ($ref) ==="
    for g in "$run"/out/*.gbz; do
        echo "--- $(basename "$g")"
        vg stats -lz "$g" || true
    done | tee "$run/logs/graph_stats.txt"

    echo "$ref" > "$run/out/REFERENCE.txt"

    # Copy results home, then free scratch space for the next reference
    mkdir -p "$dest"
    cp -a "$run/out/." "$dest/" || return 1
    cp -a "$run/logs"  "$dest/" || return 1
    rm -rf "$run"
    CURRENT_REF=""
    echo "=== Finished reference $ref -> $dest ==="
}

# === RUN ===
failed=()
for ref in "${refs[@]}"; do
    if ! run_one "$ref"; then
        echo "ERROR: pangenome with reference $ref failed (see pangenome_ref_$ref/logs/)" >&2
        save_results
        CURRENT_REF=""
        failed+=("$ref")
    fi
done

echo
if (( ${#failed[@]} > 0 )); then
    echo "=== Done with failures: ${failed[*]} ==="
    exit 1
fi
echo "=== All requested pangenomes completed successfully: ${refs[*]} ==="
