version 1.0

# IV110 — cloud port of the six-stage Illumina processing sequence.
# Status: structurally drafted; untested on Terra. Requires verified container
# images that contain the explicitly named tools. Graph variant naming may need
# harmonization before exact coordinate-based comparison.
workflow ArabidopsisIlluminaComparison {
  input {
    File reads_1
    File reads_2
    File reference_fasta
    File reference_fai
    File bwa_amb
    File bwa_ann
    File bwa_bwt
    File bwa_pac
    File bwa_sa
    File graph_gbz
    File graph_dist
    File graph_min
    File graph_zipcodes
    String sample = "SRR33482131"
    String fastqc_multiqc_docker
    String fastp_docker
    String mapping_docker
    String graph_docker
    String bcftools_docker
    Boolean compare_variants = false
  }
  # 01: raw read QC
  call ReadQC as RawQC { input: r1=reads_1, r2=reads_2, sample=sample, docker_image=fastqc_multiqc_docker }
  # 02: trimming and QC (source fastp parameters)
  call TrimReads { input: r1=reads_1, r2=reads_2, sample=sample, docker_image=fastp_docker }
  call ReadQC as TrimmedQC { input: r1=TrimReads.trimmed_r1, r2=TrimReads.trimmed_r2, sample=sample + "_trimmed", docker_image=fastqc_multiqc_docker }
  # 03a/03b independent mapping branches
  call MapLinear { input: r1=TrimReads.trimmed_r1, r2=TrimReads.trimmed_r2,
    ref=reference_fasta, fai=reference_fai, amb=bwa_amb, ann=bwa_ann, bwt=bwa_bwt,
    pac=bwa_pac, sa=bwa_sa, sample=sample, docker_image=mapping_docker }
  call MapGraph { input: r1=TrimReads.trimmed_r1, r2=TrimReads.trimmed_r2,
    gbz=graph_gbz, dist=graph_dist, minidx=graph_min, zipcodes=graph_zipcodes,
    sample=sample, docker_image=graph_docker }
  # 04: mapping statistics
  call MappingStatistics { input: bam=MapLinear.bam, bai=MapLinear.bai, gam=MapGraph.gam,
    sample=sample, docker_image=graph_docker }
  # 05a/05b independent variant branches
  call CallGraph { input: gam=MapGraph.gam, gbz=graph_gbz,
    sample=sample, docker_image=graph_docker }
  call CallLinear { input: bam=MapLinear.bam, bai=MapLinear.bai,
    ref=reference_fasta, fai=reference_fai, docker_image=bcftools_docker }
  if (compare_variants) {
    call CompareVariants { input: graph_vcf=CallGraph.filtered_vcf,
      linear_vcf=CallLinear.filtered_vcf,
      docker_image=bcftools_docker }
  }
  output {
    File raw_multiqc = RawQC.multiqc_html
    File trimmed_r1 = TrimReads.trimmed_r1
    File trimmed_r2 = TrimReads.trimmed_r2
    File fastp_json = TrimReads.report_json
    File trimmed_multiqc = TrimmedQC.multiqc_html
    File linear_bam = MapLinear.bam
    File linear_bai = MapLinear.bai
    File graph_gam = MapGraph.gam
    File mapping_stats = MappingStatistics.summary
    File graph_vcf = CallGraph.filtered_vcf
    File linear_vcf = CallLinear.filtered_vcf
    File? comparison_stats = CompareVariants.summary
  }
}

task ReadQC {
  input { File r1; File r2; String sample; String docker_image }
  command <<<
    set -euo pipefail
    mkdir -p qc
    fastqc -t 4 --outdir qc "~{r1}" "~{r2}"
    multiqc qc --force --outdir qc --filename multiqc_report.html
  >>>
  output { File multiqc_html = "qc/multiqc_report.html" }
  runtime { docker: docker_image; cpu: 4; memory: "8 GB"; disks: "local-disk 80 HDD" }
}

task TrimReads {
  input { File r1; File r2; String sample; String docker_image }
  command <<<
    set -euo pipefail
    fastp --in1 "~{r1}" --in2 "~{r2}" \
      --out1 "~{sample}_1_trimmed.fastq.gz" --out2 "~{sample}_2_trimmed.fastq.gz" \
      --detect_adapter_for_pe --trim_poly_g --qualified_quality_phred 20 \
      --length_required 30 --cut_tail --cut_tail_mean_quality 30 --average_qual 30 \
      --thread 8 --html fastp.html --json fastp.json
  >>>
  output {
    File trimmed_r1 = "~{sample}_1_trimmed.fastq.gz"
    File trimmed_r2 = "~{sample}_2_trimmed.fastq.gz"
    File report_json = "fastp.json"
    File report_html = "fastp.html"
  }
  runtime { docker: docker_image; cpu: 8; memory: "8 GB"; disks: "local-disk 100 HDD" }
}

task MapLinear {
  input {
    File r1; File r2; File ref; File fai; File amb; File ann; File bwt; File pac; File sa
    String sample; String docker_image
  }
  command <<<
    set -euo pipefail
    ln -s "~{ref}" ref.fa
    ln -s "~{fai}" ref.fa.fai
    ln -s "~{amb}" ref.fa.amb
    ln -s "~{ann}" ref.fa.ann
    ln -s "~{bwt}" ref.fa.bwt
    ln -s "~{pac}" ref.fa.pac
    ln -s "~{sa}" ref.fa.sa
    bwa mem -t 8 -R '@RG\tID:~{sample}\tSM:~{sample}\tPL:ILLUMINA' ref.fa "~{r1}" "~{r2}" | samtools sort -@ 8 -o aligned.bam -
    samtools index aligned.bam
  >>>
  output { File bam = "aligned.bam"; File bai = "aligned.bam.bai" }
  runtime { docker: docker_image; cpu: 8; memory: "32 GB"; disks: "local-disk 150 HDD" }
}

task MapGraph {
  input { File r1; File r2; File gbz; File dist; File minidx; File zipcodes; String sample; String docker_image }
  command <<<
    set -euo pipefail
    vg giraffe -Z "~{gbz}" -d "~{dist}" -m "~{minidx}" -z "~{zipcodes}" \
      -f "~{r1}" -f "~{r2}" -t 8 > "~{sample}.gam"
  >>>
  output { File gam = "~{sample}.gam" }
  runtime { docker: docker_image; cpu: 8; memory: "64 GB"; disks: "local-disk 180 HDD" }
}

task MappingStatistics {
  input { File bam; File bai; File gam; String sample; String docker_image }
  command <<<
    set -euo pipefail
    vg stats -a "~{gam}" > graph_stats.txt
    samtools flagstat "~{bam}" > linear_flagstat.txt
    printf 'method\tmetric\tvalue\n' > mapping_summary.tsv
    awk '/mapped \(/ {print "linear\tmapped_count\t" $1; exit}' linear_flagstat.txt >> mapping_summary.tsv
    vg view -aj "~{gam}" | python3 -c 'import json,sys; n=m=0
for line in sys.stdin:
 a=json.loads(line); n+=1; m+=bool(a.get("path",{}).get("mapping"))
print("graph\\tmapped_count\\t%s" % m); print("graph\\ttotal_count\\t%s" % n)' >> mapping_summary.tsv
  >>>
  output { File summary = "mapping_summary.tsv"; File graph_stats = "graph_stats.txt"; File linear_flagstat = "linear_flagstat.txt" }
  runtime { docker: docker_image; cpu: 4; memory: "16 GB"; disks: "local-disk 150 HDD" }
}

task CallGraph {
  input { File gam; File gbz; String sample; String docker_image }
  command <<<
    set -euo pipefail
    vg pack -x "~{gbz}" -g "~{gam}" -Q 0 -t 8 -o support.pack
    vg call -k support.pack -s "~{sample}" -t 8 "~{gbz}" > graph.raw.vcf
    bgzip -c graph.raw.vcf > graph.raw.vcf.gz
    bcftools index -t graph.raw.vcf.gz
    # These are graph-coordinate calls: normalization to a linear reference and
    # contig harmonization require an explicit, validated mapping before isec.
    bcftools view -i 'QUAL>=20 && FMT/DP>=10' -Oz -o graph.filtered.vcf.gz graph.raw.vcf.gz
    bcftools index -t graph.filtered.vcf.gz
  >>>
  output { File filtered_vcf = "graph.filtered.vcf.gz"; File raw_vcf = "graph.raw.vcf.gz" }
  runtime { docker: docker_image; cpu: 8; memory: "64 GB"; disks: "local-disk 200 HDD" }
}

task CallLinear {
  input { File bam; File bai; File ref; File fai; String docker_image }
  command <<<
    set -euo pipefail
    ln -s "~{ref}" ref.fa
    ln -s "~{fai}" ref.fa.fai
    ln -s "~{bam}" aligned.bam
    ln -s "~{bai}" aligned.bam.bai
    bcftools mpileup --threads 4 -Ou -f ref.fa -a FORMAT/DP,FORMAT/AD aligned.bam | \
      bcftools call --threads 4 -mv -Ou | \
      bcftools norm -m -any --check-ref s -f ref.fa -Oz -o linear.raw.vcf.gz
    bcftools index -t linear.raw.vcf.gz
    bcftools view -i 'QUAL>=20 && FMT/DP>=10' -Oz -o linear.filtered.vcf.gz linear.raw.vcf.gz
    bcftools index -t linear.filtered.vcf.gz
  >>>
  output { File filtered_vcf = "linear.filtered.vcf.gz"; File raw_vcf = "linear.raw.vcf.gz" }
  runtime { docker: docker_image; cpu: 4; memory: "16 GB"; disks: "local-disk 150 HDD" }
}

task CompareVariants {
  input { File graph_vcf; File linear_vcf; String docker_image }
  command <<<
    set -euo pipefail
    # Count-only comparison: exact intersection requires coordinate harmonization.
    printf 'method\tfiltered_variant_count\n' > comparison.tsv
    printf 'graph\t' >> comparison.tsv
    bcftools view -H "~{graph_vcf}" | wc -l >> comparison.tsv
    printf 'linear\t' >> comparison.tsv
    bcftools view -H "~{linear_vcf}" | wc -l >> comparison.tsv
  >>>
  output { File summary = "comparison.tsv" }
  runtime { docker: docker_image; cpu: 2; memory: "8 GB"; disks: "local-disk 80 HDD" }
}
