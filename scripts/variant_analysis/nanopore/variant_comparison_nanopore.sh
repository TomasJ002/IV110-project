#!/bin/bash
#PBS -N variant_comparison
#PBS -l select=1:ncpus=4:mem=16gb:scratch_local=30gb
#PBS -l walltime=04:30:00
#PBS -j oe

set -euo pipefail

# === ACTIVATE SHARED TEAM ENVIRONMENT (reads_runtime) ===
PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
export PATH="$PROJECT_DIR/tools/reads_runtime/bin:$PATH"

for TOOL in bcftools awk python3; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: '$TOOL' is not executable in PATH"
        exit 1
    fi
done

echo "Using bcftools: $(which bcftools)"
bcftools --version | head -n 1

# === CONFIGURATION ===
THREADS=4
SAMPLE_NAME="SRR39919499"

PANGENOME_VCF_DIR="$PROJECT_DIR/vg_variantcall_nanopore2"
LINEAR_VCF_DIR="$PROJECT_DIR/variants_nanopore_fixed"

PG_RAW="$PANGENOME_VCF_DIR/${SAMPLE_NAME}.vcf"
PG_FILT="$PANGENOME_VCF_DIR/${SAMPLE_NAME}.filtered.vcf.gz"
LIN_RAW="$LINEAR_VCF_DIR/${SAMPLE_NAME}_linear_nuclear.raw.norm.vcf.gz"
LIN_FILT="$LINEAR_VCF_DIR/${SAMPLE_NAME}_linear_nuclear.filtered.vcf.gz"

OUTDIR="$PROJECT_DIR/long_read_variant_comparison"
ISEC_OUTDIR="$OUTDIR/isec_filtered"

COUNTS_TSV="$OUTDIR/${SAMPLE_NAME}_variant_counts_comparison.tsv"
ISEC_TSV="$OUTDIR/${SAMPLE_NAME}_variant_concordance_isec.tsv"
QUAL_DP_TSV="$OUTDIR/${SAMPLE_NAME}_quality_depth_by_category.tsv"
LENGTHS_TSV="$OUTDIR/${SAMPLE_NAME}_variant_lengths_filtered.tsv"
CHR_TSV="$OUTDIR/${SAMPLE_NAME}_per_chromosome_variants.tsv"
WINDOW_TSV="$OUTDIR/${SAMPLE_NAME}_1Mb_window_density.tsv"

# Verify all required VCF inputs and indices exist before staging
for FILE in "$PG_RAW" "$PG_FILT" "$LIN_RAW" "$LIN_FILT"; do

    # Check whether the VCF file exists
    if [ ! -f "$FILE" ]; then
        echo "ERROR: Required VCF file not found: $FILE"
        exit 1
    fi

    # Check index only for compressed VCF files
    if [[ "$FILE" == *.vcf.gz ]]; then
        if [ ! -f "${FILE}.tbi" ] && [ ! -f "${FILE}.csi" ]; then
            echo "ERROR: Index file not found for compressed VCF: $FILE"
            exit 1
        fi
    fi

done

mkdir -p "$OUTDIR" "$ISEC_OUTDIR"

# Fast local working directory on compute node SCRATCHDIR
WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/variant_comp_${SAMPLE_NAME}"
mkdir -p "$WORKDIR/input" "$WORKDIR/isec" "$WORKDIR/out"

clean_scratch() {
    echo "=== Cleaning up SCRATCHDIR ==="
    rm -rf "$WORKDIR"
}
trap clean_scratch EXIT

echo "=== 1. Staging normalized and filtered VCFs to SCRATCHDIR ==="
cp "$PG_RAW"* "$PG_FILT"* "$LIN_RAW"* "$LIN_FILT"* "$WORKDIR/input/"

LOCAL_PG_RAW="$WORKDIR/input/$(basename "$PG_RAW")"
LOCAL_PG_FILT="$WORKDIR/input/$(basename "$PG_FILT")"
LOCAL_LIN_RAW="$WORKDIR/input/$(basename "$LIN_RAW")"
LOCAL_LIN_FILT="$WORKDIR/input/$(basename "$LIN_FILT")"

# ==============================================================================
# BLOCK 1: UNIFIED VARIANT COUNTS & Ti/Tv RATIO (RAW vs. FILTERED)
# ==============================================================================
echo "=== 2. [Block 1] Computing variant counts and Ti/Tv ratio ==="
echo -e "Method\tStage\tTotal_Variants\tSNPs\tSmall_Indels_lt50bp\tTotal_SVs_ge50bp\tSV_Insertions\tSV_Deletions\tTi_Tv_Ratio" > "$WORKDIR/out/counts.tsv"

summarize_vcf() {
    local METHOD=$1
    local STAGE=$2
    local VCF_FILE=$3

    local TITV
    TITV=$(bcftools stats "$VCF_FILE" | awk '$1=="TSTV" {if (++c==1) print $5}')
    [ -z "$TITV" ] && TITV="NA"

    bcftools view -H "$VCF_FILE" | awk -v m="$METHOD" -v s="$STAGE" -v titv="$TITV" '
    BEGIN {snps=0; indels=0; sv_ins=0; sv_del=0}
    {
        ref_len = length($4)
        alt_len = length($5)
        diff = alt_len - ref_len
        if (ref_len == 1 && alt_len == 1) {
            snps++
        } else if (diff >= 50) {
            sv_ins++
        } else if (diff <= -50) {
            sv_del++
        } else {
            indels++
        }
    }
    END {
        tot = snps + indels + sv_ins + sv_del
        sv_tot = sv_ins + sv_del
        printf "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n", m, s, tot, snps, indels, sv_tot, sv_ins, sv_del, titv
    }' >> "$WORKDIR/out/counts.tsv"
}

summarize_vcf "Pangenome_Col0_vg_call" "RAW_normalized" "$LOCAL_PG_RAW"
summarize_vcf "Pangenome_Col0_vg_call" "FILTERED_QUAL20_DP10" "$LOCAL_PG_FILT"
summarize_vcf "Linear_Col0_bcftools"   "RAW_normalized" "$LOCAL_LIN_RAW"
summarize_vcf "Linear_Col0_bcftools"   "FILTERED_QUAL20_DP10" "$LOCAL_LIN_FILT"

column -t -s $'\t' "$WORKDIR/out/counts.tsv" || cat "$WORKDIR/out/counts.tsv"

# ==============================================================================
# BLOCK 2: EXACT CONCORDANCE / INTERSECTION (bcftools isec on filtered VCFs)
# ==============================================================================
echo "=== 3. [Block 2] Computing exact variant intersection (bcftools isec) ==="
# 0000.vcf.gz = Pangenome_Only | 0001.vcf.gz = Linear_Only | 0002.vcf.gz = Shared (from Pangenome)
bcftools isec --threads "$THREADS" -Oz -p "$WORKDIR/isec" "$LOCAL_PG_FILT" "$LOCAL_LIN_FILT"

echo -e "Category\tTotal_Variants\tSNPs\tSmall_Indels_lt50bp\tStructural_Variants_ge50bp\tSV_Insertions\tSV_Deletions" > "$WORKDIR/out/isec.tsv"

summarize_isec_partition() {
    local LABEL=$1
    local VCF_FILE=$2
    bcftools view -H "$VCF_FILE" | awk -v lbl="$LABEL" '
    BEGIN {snps=0; indels=0; sv_ins=0; sv_del=0}
    {
        ref_len = length($4)
        alt_len = length($5)
        diff = alt_len - ref_len
        if (ref_len == 1 && alt_len == 1) {
            snps++
        } else if (diff >= 50) {
            sv_ins++
        } else if (diff <= -50) {
            sv_del++
        } else {
            indels++
        }
    }
    END {
        tot = snps + indels + sv_ins + sv_del
        sv_tot = sv_ins + sv_del
        printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\n", lbl, tot, snps, indels, sv_tot, sv_ins, sv_del
    }' >> "$WORKDIR/out/isec.tsv"
}

summarize_isec_partition "Shared_Both_Methods" "$WORKDIR/isec/0002.vcf.gz"
summarize_isec_partition "Pangenome_Only"      "$WORKDIR/isec/0000.vcf.gz"
summarize_isec_partition "Linear_Only"         "$WORKDIR/isec/0001.vcf.gz"

column -t -s $'\t' "$WORKDIR/out/isec.tsv" || cat "$WORKDIR/out/isec.tsv"

# ==============================================================================
# BLOCK 3: QUAL & DEPTH (DP) DISTRIBUTION BY INTERSECTION CATEGORY
# ==============================================================================
echo "=== 4. [Block 3] Evaluating QUAL and FMT/DP across Shared vs. Method-Specific calls ==="
python3 -c '
import subprocess, sys, math

partitions = [
    ("Shared_Both_Methods", sys.argv[1]),
    ("Pangenome_Only",      sys.argv[2]),
    ("Linear_Only",         sys.argv[3]),
]
out_path = sys.argv[4]

def quantiles(vals):
    if not vals:
        return ("NA", "NA", "NA", "NA")
    s = sorted(vals)
    n = len(s)
    def pct(p):
        idx = (n - 1) * p
        lo = math.floor(idx)
        hi = math.ceil(idx)
        if lo == hi:
            return s[lo]
        return s[lo] * (hi - idx) + s[hi] * (idx - lo)
    mean_v = sum(s) / n
    return (f"{pct(0.25):.2f}", f"{pct(0.50):.2f}", f"{pct(0.75):.2f}", f"{mean_v:.2f}")

with open(out_path, "w") as out:
    out.write("Category\tVariant_Class\tCount\tQUAL_Q25\tQUAL_Median\tQUAL_Q75\tQUAL_Mean\tDP_Q25\tDP_Median\tDP_Q75\tDP_Mean\n")
    for label, vcf in partitions:
        data = {
            "All":         {"qual": [], "dp": []},
            "SNP":         {"qual": [], "dp": []},
            "Small_Indel": {"qual": [], "dp": []},
            "SV_ge50bp":   {"qual": [], "dp": []},
        }
        cmd = ["bcftools", "query", "-f", "%REF\t%ALT\t%QUAL\t[%DP]\n", vcf]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            ref, alt, q_str, dp_str = parts[0], parts[1], parts[2], parts[3]
            diff = len(alt) - len(ref)
            if len(ref) == 1 and len(alt) == 1:
                vclass = "SNP"
            elif abs(diff) >= 50:
                vclass = "SV_ge50bp"
            else:
                vclass = "Small_Indel"

            for grp in ("All", vclass):
                if q_str not in (".", ""):
                    try:
                        data[grp]["qual"].append(float(q_str))
                    except ValueError:
                        pass
                if dp_str not in (".", ""):
                    try:
                        data[grp]["dp"].append(float(dp_str))
                    except ValueError:
                        pass
        proc.wait()

        for grp in ("All", "SNP", "Small_Indel", "SV_ge50bp"):
            cnt = max(len(data[grp]["qual"]), len(data[grp]["dp"]))
            q25, q50, q75, qmean = quantiles(data[grp]["qual"])
            d25, d50, d75, dmean = quantiles(data[grp]["dp"])
            out.write(f"{label}\t{grp}\t{cnt}\t{q25}\t{q50}\t{q75}\t{qmean}\t{d25}\t{d50}\t{d75}\t{dmean}\n")
' "$WORKDIR/isec/0002.vcf.gz" "$WORKDIR/isec/0000.vcf.gz" "$WORKDIR/isec/0001.vcf.gz" "$WORKDIR/out/qual_dp.tsv"

column -t -s $'\t' "$WORKDIR/out/qual_dp.tsv" || cat "$WORKDIR/out/qual_dp.tsv"

# ==============================================================================
# BLOCK 4: VARIANT LENGTH DISTRIBUTION (FILTERED VCFs)
# ==============================================================================
echo "=== 5. [Block 4] Exporting variant length distributions for R ==="
echo -e "Method\tChrom\tPos\tVariant_Class\tLength_Diff\tAbs_Length" > "$WORKDIR/out/lengths.tsv"

export_lengths() {
    local METHOD=$1
    local VCF_FILE=$2
    bcftools view -H "$VCF_FILE" | awk -v m="$METHOD" '
    {
        ref_len = length($4)
        alt_len = length($5)
        diff = alt_len - ref_len
        abs_diff = (diff < 0) ? -diff : diff
        if (ref_len == 1 && alt_len == 1) {
            vclass = "SNP"
        } else if (diff >= 50) {
            vclass = "SV_Insertion"
        } else if (diff <= -50) {
            vclass = "SV_Deletion"
        } else if (diff > 0) {
            vclass = "Small_Insertion"
        } else {
            vclass = "Small_Deletion"
        }
        printf "%s\t%s\t%s\t%s\t%d\t%d\n", m, $1, $2, vclass, diff, abs_diff
    }' >> "$WORKDIR/out/lengths.tsv"
}

export_lengths "Pangenome_Col0_vg_call" "$LOCAL_PG_FILT"
export_lengths "Linear_Col0_bcftools"   "$LOCAL_LIN_FILT"

# ==============================================================================
# BLOCK 5: PER-CHROMOSOME & 1 Mb WINDOW VARIANT DENSITY
# ==============================================================================
echo "=== 6. [Block 5] Computing per-chromosome and 1 Mb window variant densities ==="
python3 -c '
import subprocess, sys
from collections import defaultdict

partitions = [
    ("Shared_Both_Methods", sys.argv[1]),
    ("Pangenome_Only",      sys.argv[2]),
    ("Linear_Only",         sys.argv[3]),
]
chr_out_path = sys.argv[4]
win_out_path = sys.argv[5]

chr_counts = defaultdict(lambda: [0, 0, 0, 0])  # [total, snp, small_indel, sv]
win_counts = defaultdict(lambda: [0, 0, 0, 0])  # [total, snp, small_indel, sv]

for label, vcf in partitions:
    cmd = ["bcftools", "view", "-H", vcf]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        fields = line.split("\t", 6)
        if len(fields) < 5:
            continue
        chrom = fields[0]
        pos = int(fields[1])
        ref_len = len(fields[3])
        alt_len = len(fields[4])
        diff = alt_len - ref_len

        win_mb = (pos - 1) // 1_000_000  # 0-based Mb bin (0 = 0-1 Mb, 1 = 1-2 Mb, ...)

        chr_counts[(chrom, label)][0] += 1
        win_counts[(chrom, win_mb, label)][0] += 1

        if ref_len == 1 and alt_len == 1:
            chr_counts[(chrom, label)][1] += 1
            win_counts[(chrom, win_mb, label)][1] += 1
        elif abs(diff) >= 50:
            chr_counts[(chrom, label)][3] += 1
            win_counts[(chrom, win_mb, label)][3] += 1
        else:
            chr_counts[(chrom, label)][2] += 1
            win_counts[(chrom, win_mb, label)][2] += 1
    proc.wait()

with open(chr_out_path, "w") as out_c:
    out_c.write("Chrom\tCategory\tTotal_Variants\tSNPs\tSmall_Indels_lt50bp\tStructural_Variants_ge50bp\n")
    for (chrom, label) in sorted(chr_counts.keys()):
        tot, snp, ind, sv = chr_counts[(chrom, label)]
        out_c.write(f"{chrom}\t{label}\t{tot}\t{snp}\t{ind}\t{sv}\n")

with open(win_out_path, "w") as out_w:
    out_w.write("Chrom\tWindow_Start_Mb\tWindow_End_Mb\tCategory\tTotal_Variants\tSNPs\tSmall_Indels_lt50bp\tStructural_Variants_ge50bp\n")
    for (chrom, win_mb, label) in sorted(win_counts.keys()):
        tot, snp, ind, sv = win_counts[(chrom, win_mb, label)]
        out_w.write(f"{chrom}\t{win_mb}\t{win_mb + 1}\t{label}\t{tot}\t{snp}\t{ind}\t{sv}\n")
' "$WORKDIR/isec/0002.vcf.gz" "$WORKDIR/isec/0000.vcf.gz" "$WORKDIR/isec/0001.vcf.gz" "$WORKDIR/out/chr.tsv" "$WORKDIR/out/win.tsv"

# ==============================================================================
# COPY ALL OUTPUTS TO PROJECT DIRECTORY
# ==============================================================================
echo "=== 7. Copying summary tables and intersection VCFs to $OUTDIR ==="
cp "$WORKDIR/out/counts.tsv"  "$COUNTS_TSV"
cp "$WORKDIR/out/isec.tsv"    "$ISEC_TSV"
cp "$WORKDIR/out/qual_dp.tsv" "$QUAL_DP_TSV"
cp "$WORKDIR/out/lengths.tsv" "$LENGTHS_TSV"
cp "$WORKDIR/out/chr.tsv"     "$CHR_TSV"
cp "$WORKDIR/out/win.tsv"     "$WINDOW_TSV"
cp "$WORKDIR/isec/0000.vcf.gz"* "$WORKDIR/isec/0001.vcf.gz"* "$WORKDIR/isec/0002.vcf.gz"* "$ISEC_OUTDIR/"

echo "=== Variant comparison completed successfully! Output files: ==="
ls -lh "$OUTDIR"/*.tsv
