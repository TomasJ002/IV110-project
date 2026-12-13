
#!/bin/bash
#PBS -N arabidopsis_QC
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=24:00:00
#PBS -j oe

set -euo pipefail

cd "$PBS_O_WORKDIR" || exit 1
source "$PBS_O_WORKDIR/.venv/bin/activate"

# === CONFIGURATION ===
THREADS=16
WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/arabidopsis_qc"
OUTDIR="$PBS_O_WORKDIR/qc"
DBDIR="$PBS_O_WORKDIR/compleasm_db"
mkdir -p "$WORKDIR/tmp"

export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

ecotypes=(
    Col-0
    Can-0
    Tac-0
    Neo-6
    Lerik-1
    Ker-5
    UKID93
    IP-Pal0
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

mkdir -p "$WORKDIR/genomes"
mkdir -p "$WORKDIR/results/compleasm"
mkdir -p "$OUTDIR/compleasm"

# Save results when the job exits
save_results() {
    if [[ -d "$WORKDIR/results" ]]; then
        cp -a "$WORKDIR/results/." "$OUTDIR/" || true
    fi
}
trap save_results EXIT

echo "=== Checking tools ==="
command -v quast.py
command -v compleasm

echo "=== Checking Compleasm database ==="
if [[ ! -d "$DBDIR/brassicales_odb12" ]]; then
    echo "ERROR: Missing Compleasm database at $DBDIR" >&2
    exit 1
fi

echo "=== Copying genome assemblies ==="
assemblies=()

for i in "${!ecotypes[@]}"; do
    ecotype="${ecotypes[$i]}"
    filename="${files[$i]}"

    if [[ ! -s "$PBS_O_WORKDIR/$filename" ]]; then
        echo "ERROR: Missing or empty $filename" >&2
        exit 1
    fi

    cp "$PBS_O_WORKDIR/$filename" \
       "$WORKDIR/genomes/$ecotype.fa"

    assemblies+=("$WORKDIR/genomes/$ecotype.fa")
    echo "Prepared: $ecotype"
done

echo "=== Running QUAST ==="

quast.py "${assemblies[@]}" \
    --labels "$(IFS=,; echo "${ecotypes[*]}")" \
    --threads "$THREADS" \
    --large \
    --min-contig 500 \
    --output-dir "$WORKDIR/results/quast"

cp -a "$WORKDIR/results/quast" "$OUTDIR/"

echo "=== Running Compleasm ==="

for i in "${!ecotypes[@]}"; do
    ecotype="${ecotypes[$i]}"

    echo "Compleasm: $ecotype"

    compleasm run \
        -a "${assemblies[$i]}" \
        -o "$WORKDIR/results/compleasm/$ecotype" \
        -l brassicales \
        --odb odb12 \
        -L "$DBDIR" \
        -t "$THREADS"

    cp -a "$WORKDIR/results/compleasm/$ecotype" \
        "$OUTDIR/compleasm/"
done

echo "=== QC completed successfully ==="
