#!/bin/bash
#PBS -N athal_pggb
#PBS -l select=1:ncpus=16:mem=128gb:scratch_local=200gb
#PBS -l walltime=48:00:00
#PBS -j oe
#
# PGGB pangenome of the same 8 A. thaliana assemblies as pangenome.sh
# (same genome preparation, same names, Col0 as the VCF reference), so the
# result can be compared directly with the Minigraph-Cactus graph.
#
# PGGB is run per chromosome (standard practice): Chr1 of all 8 genomes
# together, then Chr2, ... The 5 chromosome graphs are then combined.
#
# USAGE
#   1) All chromosomes one after another, then combine (simplest):
#        qsub pggb.sh
#   2) Faster: one job per chromosome in parallel, then combine:
#        qsub -J 1-5 pggb.sh
#        qsub -v MODE=combine pggb.sh      # after all 5 array jobs have finished
#   3) One chromosome only (e.g. a quick test):
#        qsub -v CHR=Chr4 pggb.sh
#   Optional: also build vg giraffe indexes for read mapping:
#        qsub -v MODE=combine,GIRAFFE=1 pggb.sh
#
# OUTPUT  pangenome_pggb/
#   chromosomes/ChrN/        full PGGB output per chromosome (incl. odgi viz PNGs)
#   athal.og, athal.gfa.gz, athal.gbz   combined graph (PGGB does not clip)
#   athal.raw.vcf.gz         variants vs Col0 as produced (nested sites)
#   athal.vcf.gz             flattened with vcfbub like Minigraph-Cactus does
#   logs/                    kept/dropped sequences, odgi and vg statistics
#   Same file names as pangenome/, so you can run:
#        qsub -v PG=pangenome_pggb graph_stats.sh

set -euo pipefail

cd "$PBS_O_WORKDIR" || exit 1

# === ENVIRONMENT ===
# vg, bcftools, samtools, panacus from the project venv:
source "$PBS_O_WORKDIR/.venv/bin/activate"
# If pggb (with odgi, wfmash, seqwish, smoothxg, vcfbub) is in a conda
# environment, uncomment and adjust these three lines:
# module add mambaforge
# eval "$(conda shell.bash hook)"
# conda activate /storage/plzen1/home/pavlinap/.conda/envs/pggb

# === CONFIGURATION ===
THREADS=16
REF=Col0                   # reference for the VCF (coordinates), as in pangenome.sh
NAME=athal                 # prefix for output files (same as pangenome.sh)
HAP=1                      # PanSN haplotype number; accessions are inbred = haploid
SEG_LEN=5000               # pggb -s: segment length for mapping (pggb default)
MAP_PID=90                 # pggb -p: minimum mapping identity in % (pggb default)
VCFBUB_MAX=100000          # flatten VCF like Minigraph-Cactus (alleles up to 100 kb)
MODE="${MODE:-run}"        # run | combine
GIRAFFE="${GIRAFFE:-0}"    # 1 = also build vg giraffe indexes from the combined graph
ALL_CHROMS=(Chr1 Chr2 Chr3 Chr4 Chr5)

OUTDIR="$PBS_O_WORKDIR/pangenome_pggb"
JOBTAG="${PBS_JOBID%%.*}${PBS_ARRAY_INDEX:+_$PBS_ARRAY_INDEX}"
WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/pggb_${JOBTAG}"

mkdir -p "$WORKDIR/tmp" "$WORKDIR/genomes" "$WORKDIR/prep_logs" \
         "$OUTDIR/logs" "$OUTDIR/chromosomes"
export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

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

# === WHICH CHROMOSOME(S) TO RUN ===
is_chrom() { [[ " ${ALL_CHROMS[*]} " == *" $1 "* ]]; }

chroms=()
if [[ "$MODE" == "combine" ]]; then
    :   # no PGGB runs, only combine existing chromosome graphs
elif [[ "$MODE" != "run" ]]; then
    echo "ERROR: MODE must be 'run' or 'combine', not '$MODE'" >&2; exit 1
elif [[ -n "${PBS_ARRAY_INDEX:-}" ]]; then
    idx=$(( PBS_ARRAY_INDEX - 1 ))
    if (( idx < 0 || idx >= ${#ALL_CHROMS[@]} )); then
        echo "ERROR: array index $PBS_ARRAY_INDEX out of range 1-${#ALL_CHROMS[@]}" >&2; exit 1
    fi
    chroms=("${ALL_CHROMS[$idx]}")
elif [[ -n "${CHR:-}" ]]; then
    is_chrom "$CHR" || { echo "ERROR: CHR=$CHR is not one of: ${ALL_CHROMS[*]}" >&2; exit 1; }
    chroms=("$CHR")
else
    chroms=("${ALL_CHROMS[@]}")
fi
echo "Mode: $MODE   Chromosomes to build: ${chroms[*]:-none}   Giraffe indexes: $GIRAFFE"

# Copy back whatever exists if the job ends unexpectedly (e.g. walltime)
CURRENT_CHR=""
save_results() {
    cp -a "$WORKDIR"/prep_logs/. "$OUTDIR/logs/" 2>/dev/null || true
    if [[ -n "$CURRENT_CHR" && -d "$WORKDIR/run_$CURRENT_CHR/out" ]]; then
        mkdir -p "$OUTDIR/chromosomes/${CURRENT_CHR}_INCOMPLETE"
        cp -a "$WORKDIR/run_$CURRENT_CHR/out/." "$OUTDIR/chromosomes/${CURRENT_CHR}_INCOMPLETE/" 2>/dev/null || true
    fi
}
trap save_results EXIT

echo "=== Checking tools ==="
need=(vg bcftools samtools bgzip odgi)
(( ${#chroms[@]} > 0 )) && need+=(pggb python3)
for t in "${need[@]}"; do
    command -v "$t" || { echo "ERROR: $t not found in PATH (see ENVIRONMENT section)" >&2; exit 1; }
done
vg version | head -n 1
command -v pggb >/dev/null && { pggb --version 2>&1 | head -n 1 || true; }
command -v vcfbub >/dev/null || echo "NOTE: vcfbub not found; athal.vcf.gz will be the unflattened VCF"

# ---------------------------------------------------------------------------
# PREPARE GENOMES: identical filtering to pangenome.sh, but sequence names in
# PanSN format (sample#haplotype#contig), which PGGB uses to tell genomes apart.
# ---------------------------------------------------------------------------
prepare_genomes() {
    echo "=== Preparing genomes (nuclear chromosomes only, PanSN names) ==="
    for i in "${!samples[@]}"; do
        local sample="${samples[$i]}" filename="${files[$i]}"
        local out="$WORKDIR/genomes/$sample.fa"

        if [[ ! -s "$PBS_O_WORKDIR/$filename" ]]; then
            echo "ERROR: Missing or empty $filename" >&2; exit 1
        fi

        python3 - "$PBS_O_WORKDIR/$filename" "$out" "$sample" "$HAP" <<'EOF' > "$WORKDIR/prep_logs/$sample.kept.txt"
import sys, re

inp, out, sample, hap = sys.argv[1:5]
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
        fo.write(f">{sample}#{hap}#{name}\n")
        for j in range(0, len(seq), 80):
            fo.write(seq[j:j+80] + "\n")
        kept += 1
        print(f"{sample}\tKEEP\t{name}\t{len(seq)}\t{header}")

if kept == 0:
    sys.exit(f"ERROR: no sequences kept for {sample}")
if kept != 5:
    print(f"WARNING: {sample} has {kept} kept sequences (expected 5)", file=sys.stderr)
EOF
        samtools faidx "$out"
        echo "Prepared: $sample ($(cut -f1 "$out.fai" | paste -sd' ' -))"
    done
    cp -a "$WORKDIR"/prep_logs/. "$OUTDIR/logs/"
}

# ---------------------------------------------------------------------------
# ONE PGGB RUN FOR ONE CHROMOSOME
# ---------------------------------------------------------------------------
run_chrom() {
    local chr="$1"
    local run="$WORKDIR/run_$chr"
    local dest="$OUTDIR/chromosomes/$chr"
    CURRENT_CHR="$chr"

    echo
    echo "################################################################"
    echo "=== PGGB: $chr   ($(date)) ==="
    echo "################################################################"

    rm -rf "$run"
    mkdir -p "$run/out" "$run/tmp"

    # Collect this chromosome from all 8 genomes into one FASTA
    local fa="$run/${NAME}_${chr}.fa"
    : > "$fa"
    for s in "${samples[@]}"; do
        samtools faidx "$WORKDIR/genomes/$s.fa" "$s#$HAP#$chr" >> "$fa"
    done
    local n
    n=$(grep -c '^>' "$fa")
    if (( n != ${#samples[@]} )); then
        echo "ERROR: $chr found in $n of ${#samples[@]} genomes" >&2; return 1
    fi

    # PGGB needs a bgzip-compressed, indexed FASTA
    bgzip -@ "$THREADS" "$fa"
    samtools faidx "$fa.gz"

    pggb -i "$fa.gz" \
         -o "$run/out" \
         -n "${#samples[@]}" \
         -s "$SEG_LEN" \
         -p "$MAP_PID" \
         -V "$REF" \
         -t "$THREADS" \
         -D "$run/tmp" || return 1

    rm -rf "$run/tmp"
    rm -rf "$dest"
    mkdir -p "$dest"
    cp -a "$run/out/." "$dest/" || return 1
    rm -rf "$run"
    CURRENT_CHR=""
    echo "=== Finished $chr -> $dest   ($(date)) ==="
}

# ---------------------------------------------------------------------------
# COMBINE THE 5 CHROMOSOME GRAPHS INTO ONE GRAPH + ONE VCF
# ---------------------------------------------------------------------------
combine() {
    echo
    echo "=== Combining chromosome graphs ($(date)) ==="
    local c="$WORKDIR/combine"
    rm -rf "$c"; mkdir -p "$c"
    : > "$c/og.list"
    local vcfs=()

    for chr in "${ALL_CHROMS[@]}"; do
        local d="$OUTDIR/chromosomes/$chr" og vcf
        og=$( (ls "$d"/*.final.og 2>/dev/null || true) | head -n 1)
        vcf=$( (ls "$d"/*.vcf "$d"/*.vcf.gz 2>/dev/null || true) | head -n 1)
        if [[ -z "$og" || -z "$vcf" ]]; then
            echo "ERROR: $chr is incomplete (graph: ${og:-missing}, VCF: ${vcf:-missing})" >&2
            return 1
        fi
        echo "$chr: $(basename "$og"), $(basename "$vcf")"
        echo "$og" >> "$c/og.list"

        if [[ "$vcf" == *.gz ]]; then zcat "$vcf"; else cat "$vcf"; fi \
            | bcftools sort -T "$TMPDIR" -Oz -o "$c/$chr.vcf.gz"
        bcftools index -t "$c/$chr.vcf.gz"
        vcfs+=("$c/$chr.vcf.gz")
    done

    # Graph: odgi squeeze joins the 5 chromosome graphs into one
    odgi squeeze -f "$c/og.list" -o "$c/$NAME.og" -t "$THREADS"
    odgi view -i "$c/$NAME.og" -g > "$c/$NAME.gfa"
    odgi stats -i "$c/$NAME.og" -S > "$c/odgi_stats.txt"
    bgzip -@ "$THREADS" -c "$c/$NAME.gfa" > "$c/$NAME.gfa.gz"

    # GBZ (vg's compact format) so vg tools and graph_stats.sh can read it
    if ! vg gbwt -G "$c/$NAME.gfa" --gbz-format -g "$c/$NAME.gbz"; then
        echo "WARNING: GBZ conversion failed; use athal.gfa.gz / athal.og instead" >&2
        rm -f "$c/$NAME.gbz"
    fi

    # VCF: join chromosomes, rename Col0#1#ChrN -> ChrN (same as Minigraph-Cactus)
    bcftools concat -Oz -o "$c/concat.vcf.gz" "${vcfs[@]}"
    : > "$c/rename.txt"
    for chr in "${ALL_CHROMS[@]}"; do
        printf "%s#%s#%s\t%s\n" "$REF" "$HAP" "$chr" "$chr" >> "$c/rename.txt"
    done
    bcftools annotate --rename-chrs "$c/rename.txt" "$c/concat.vcf.gz" -Oz -o "$c/$NAME.raw.vcf.gz"
    bcftools index -t "$c/$NAME.raw.vcf.gz"

    # Flatten nested variants the same way Minigraph-Cactus does
    if command -v vcfbub >/dev/null; then
        vcfbub -l 0 -r "$VCFBUB_MAX" --input "$c/$NAME.raw.vcf.gz" \
            | bgzip -@ "$THREADS" > "$c/$NAME.vcf.gz"
    else
        cp "$c/$NAME.raw.vcf.gz" "$c/$NAME.vcf.gz"
    fi
    bcftools index -t "$c/$NAME.vcf.gz"
    echo "VCF chromosomes: $(bcftools view -h "$c/$NAME.vcf.gz" | grep '^##contig' \
        | sed 's/.*ID=\([^,>]*\).*/\1/' | paste -sd' ' -)"
    echo "VCF samples:     $(bcftools query -l "$c/$NAME.vcf.gz" | paste -sd' ' -)"

    # Optional: vg giraffe indexes (PGGB does not clip centromeres, so this
    # graph is harder to map to than the clipped Minigraph-Cactus graph)
    if [[ "$GIRAFFE" == "1" ]]; then
        echo "=== Building vg giraffe indexes ($(date)) ==="
        mkdir -p "$c/giraffe"
        vg autoindex --workflow giraffe -g "$c/$NAME.gfa" -p "$c/giraffe/$NAME" \
            -t "$THREADS" -T "$TMPDIR"
    fi

    # Copy results home. PGGB does not clip, so the "full" and "clipped" graph
    # are the same; the links let graph_stats.sh run unchanged.
    cp -a "$c/$NAME.og" "$c/$NAME.gfa.gz" "$c/$NAME.raw.vcf.gz"* "$c/$NAME.vcf.gz"* "$OUTDIR/"
    [[ -s "$c/$NAME.gbz" ]] && cp -a "$c/$NAME.gbz" "$OUTDIR/"
    [[ -d "$c/giraffe" ]] && cp -a "$c/giraffe" "$OUTDIR/"
    cp -a "$c/odgi_stats.txt" "$OUTDIR/logs/"
    (
        cd "$OUTDIR"
        ln -sf "$NAME.gfa.gz" "$NAME.full.gfa.gz"
        [[ -s "$NAME.gbz" ]] && ln -sf "$NAME.gbz" "$NAME.full.gbz"
        echo "$REF" > REFERENCE.txt
        true
    )

    echo "=== Graph summary ==="
    if [[ -s "$OUTDIR/$NAME.gbz" ]]; then
        vg stats -lz "$OUTDIR/$NAME.gbz" | tee "$OUTDIR/logs/graph_stats.txt"
    fi
    cat "$OUTDIR/logs/odgi_stats.txt"
    echo "=== Combined pangenome written to $OUTDIR ($(date)) ==="
}

# === RUN ===
if (( ${#chroms[@]} > 0 )); then
    prepare_genomes
    failed=()
    for chr in "${chroms[@]}"; do
        if ! run_chrom "$chr"; then
            echo "ERROR: PGGB failed for $chr (partial output in chromosomes/${chr}_INCOMPLETE)" >&2
            save_results
            CURRENT_CHR=""
            failed+=("$chr")
        fi
    done
    if (( ${#failed[@]} > 0 )); then
        echo "=== Done with failures: ${failed[*]} ==="
        exit 1
    fi
fi

# Combine when asked, or automatically after building all 5 chromosomes in one job
if [[ "$MODE" == "combine" || ${#chroms[@]} -eq ${#ALL_CHROMS[@]} ]]; then
    combine
elif [[ -n "${PBS_ARRAY_INDEX:-}" ]]; then
    echo "Array job done. After all 5 have finished:  qsub -v MODE=combine pggb.sh"
fi

echo "=== Finished ($(date)) ==="
