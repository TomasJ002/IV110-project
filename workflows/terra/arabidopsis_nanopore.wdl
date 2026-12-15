version 1.0

# IV110 — Nanopore branch, portable cloud adaptation (not Terra-execution tested).
# Requires verified containers with the named tools and shared output compatibility.
# Exact vg-vs-linear variant concordance is NOT attempted: coordinates may differ.
workflow ArabidopsisNanoporeComparison {
  input {
    File reads_fastq_gz
    File reference_fasta
    File graph_gfa
    File graph_gbz
    String sample = "SRR39919499"
    String nanoplot_docker
    String filtlong_docker
    String graphaligner_docker
    String minimap2_samtools_docker
    String vg_bcftools_docker
    String bcftools_docker
  }
  call FilterLongReads { input: reads=reads_fastq_gz, docker_image=filtlong_docker }
  call LongReadQC { input: reads=FilterLongReads.filtered, docker_image=nanoplot_docker }
  call MapGraph { input: reads=FilterLongReads.filtered, gfa=graph_gfa,
    docker_image=graphaligner_docker }
  call MapLinear { input: reads=FilterLongReads.filtered, ref=reference_fasta,
    docker_image=minimap2_samtools_docker }
  call MappingStatistics { input: gam=MapGraph.gam, bam=MapLinear.bam,
    graph_gbz=graph_gbz, docker_image=vg_bcftools_docker }
  call CallGraph { input: gam=MapGraph.gam, gbz=graph_gbz, sample=sample,
    docker_image=vg_bcftools_docker }
  call CallLinear { input: bam=MapLinear.bam, bai=MapLinear.bai, ref=reference_fasta,
    docker_image=bcftools_docker }
  call CompareVariantCounts { input: graph_vcf=CallGraph.filtered,
    linear_vcf=CallLinear.filtered, docker_image=bcftools_docker }
  output {
    File filtered_reads = FilterLongReads.filtered
    File nanoplot_summary = LongReadQC.summary
    File graph_gam = MapGraph.gam
    File linear_bam = MapLinear.bam
    File linear_bai = MapLinear.bai
    File mapping_stats = MappingStatistics.summary
    File graph_filtered_vcf = CallGraph.filtered
    File linear_filtered_vcf = CallLinear.filtered
    File variant_counts = CompareVariantCounts.report
  }
}

task FilterLongReads {
  input { File reads; String docker_image }
  command <<<
    set -euo pipefail
    filtlong --min_length 1000 "~{reads}" | gzip -c > filtered.fastq.gz
  >>>
  output { File filtered = "filtered.fastq.gz" }
  runtime { docker: docker_image; cpu: 4; memory: "8 GB"; disks: "local-disk 100 HDD" }
}

task LongReadQC {
  input { File reads; String docker_image }
  command <<<
    set -euo pipefail
    mkdir -p plots
    NanoPlot --fastq "~{reads}" --outdir plots --threads 4 --no_static
  >>>
  output { File summary = "plots/NanoStats.txt" }
  runtime { docker: docker_image; cpu: 4; memory: "12 GB"; disks: "local-disk 100 HDD" }
}

task MapGraph {
  input { File reads; File gfa; String docker_image }
  command <<<
    set -euo pipefail
    GraphAligner -g "~{gfa}" -f "~{reads}" -x vg -t 8 -a aligned.gam
  >>>
  output { File gam = "aligned.gam" }
  runtime { docker: docker_image; cpu: 8; memory: "64 GB"; disks: "local-disk 200 HDD" }
}

task MapLinear {
  input { File reads; File ref; String docker_image }
  command <<<
    set -euo pipefail
    minimap2 -ax map-ont -t 8 "~{ref}" "~{reads}" | samtools sort -@ 8 -o aligned.bam -
    samtools index aligned.bam
  >>>
  output { File bam = "aligned.bam"; File bai = "aligned.bam.bai" }
  runtime { docker: docker_image; cpu: 8; memory: "32 GB"; disks: "local-disk 150 HDD" }
}

task MappingStatistics {
  input { File gam; File bam; File graph_gbz; String docker_image }
  command <<<
    set -euo pipefail
    samtools flagstat "~{bam}" > linear.flagstat.txt
    vg stats -a "~{gam}" > graph.stats.txt
    printf 'method\treport\nlinear\tlinear.flagstat.txt\ngraph\tgraph.stats.txt\n' > summary.tsv
  >>>
  output { File summary = "summary.tsv"; File graph_report = "graph.stats.txt"; File linear_report = "linear.flagstat.txt" }
  runtime { docker: docker_image; cpu: 4; memory: "16 GB"; disks: "local-disk 120 HDD" }
}

task CallGraph {
  input { File gam; File gbz; String sample; String docker_image }
  command <<<
    set -euo pipefail
    vg pack -x "~{gbz}" -g "~{gam}" -Q 5 -t 8 -o calls.pack
    vg call "~{gbz}" -k calls.pack -s "~{sample}" > calls.vcf
    bcftools view -i 'QUAL>=20 && FMT/DP>=10' -Oz -o filtered.vcf.gz calls.vcf
    bcftools index -t filtered.vcf.gz
  >>>
  output { File raw = "calls.vcf"; File filtered = "filtered.vcf.gz"; File index = "filtered.vcf.gz.tbi" }
  runtime { docker: docker_image; cpu: 8; memory: "64 GB"; disks: "local-disk 200 HDD" }
}

task CallLinear {
  input { File bam; File bai; File ref; String docker_image }
  command <<<
    set -euo pipefail
    ln -s "~{bam}" aligned.bam
    ln -s "~{bai}" aligned.bam.bai
    ln -s "~{ref}" ref.fa
    samtools faidx ref.fa
    bcftools mpileup -Ou -f ref.fa -a FORMAT/DP,FORMAT/AD aligned.bam | \
      bcftools call -mv -Ou | \
      bcftools norm -m -any --check-ref s -f ref.fa -Oz -o raw.norm.vcf.gz
    bcftools view -i 'QUAL>=20 && FMT/DP>=10' -Oz -o filtered.vcf.gz raw.norm.vcf.gz
    bcftools index -t filtered.vcf.gz
  >>>
  output { File raw = "raw.norm.vcf.gz"; File filtered = "filtered.vcf.gz"; File index = "filtered.vcf.gz.tbi" }
  runtime { docker: docker_image; cpu: 8; memory: "32 GB"; disks: "local-disk 150 HDD" }
}

task CompareVariantCounts {
  input { File graph_vcf; File linear_vcf; String docker_image }
  command <<<
    set -euo pipefail
    printf 'method\tfiltered_variant_count\n' > comparison.tsv
    printf 'graph\t' >> comparison.tsv
    bcftools view -H "~{graph_vcf}" | wc -l >> comparison.tsv
    printf 'linear\t' >> comparison.tsv
    bcftools view -H "~{linear_vcf}" | wc -l >> comparison.tsv
  >>>
  output { File report = "comparison.tsv" }
  runtime { docker: docker_image; cpu: 2; memory: "8 GB"; disks: "local-disk 60 HDD" }
}
