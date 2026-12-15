version 1.0

# IV110 unified Illumina + Nanopore analysis; draft, requires Terra execution validation.
# Enable either or both branches with run_illumina / run_nanopore.
# Prebuilt graph files and indexes are inputs; this workflow does not construct graphs.
# All Docker images must be supplied as tested, immutable image references.
workflow ArabidopsisReadAnalysis {
  input {
    Boolean run_illumina = true
    Boolean run_nanopore = false

    # Illumina inputs
    File? reads_1
    File? reads_2
    File? reference_fasta
    File? reference_fai
    File? bwa_amb
    File? bwa_ann
    File? bwa_bwt
    File? bwa_pac
    File? bwa_sa
    File? graph_gbz
    File? graph_dist
    File? graph_min
    File? graph_zipcodes
    String sample = "SRR33482131"
    String? fastqc_multiqc_docker
    String? fastp_docker
    String? mapping_docker
    String? graph_docker
    String? bcftools_docker
    Boolean compare_variants = false

    # Nanopore inputs (separate biological sample and graph representation)
    File? nanopore_reads_fastq_gz
    File? nanopore_reference_fasta
    File? nanopore_graph_gfa
    File? nanopore_graph_gbz
    String nanopore_sample = "SRR39919499"
    String? nanoplot_docker
    String? filtlong_docker
    String? graphaligner_docker
    String? minimap2_samtools_docker
    String? vg_bcftools_docker
    String? nanopore_bcftools_docker
  }

  if (run_illumina) {
    call ReadQC as RawQC { input: r1=select_first([reads_1]), r2=select_first([reads_2]), sample=sample, docker_image=select_first([fastqc_multiqc_docker]) }
    call TrimReads { input: r1=select_first([reads_1]), r2=select_first([reads_2]), sample=sample, docker_image=select_first([fastp_docker]) }
    call ReadQC as TrimmedQC { input: r1=TrimReads.trimmed_r1, r2=TrimReads.trimmed_r2, sample=sample + "_trimmed", docker_image=select_first([fastqc_multiqc_docker]) }
    call MapLinear { input: r1=TrimReads.trimmed_r1, r2=TrimReads.trimmed_r2,
      ref=select_first([reference_fasta]), fai=select_first([reference_fai]),
      amb=select_first([bwa_amb]), ann=select_first([bwa_ann]), bwt=select_first([bwa_bwt]),
      pac=select_first([bwa_pac]), sa=select_first([bwa_sa]),
      sample=sample, docker_image=select_first([mapping_docker]) }
    call MapGraph { input: r1=TrimReads.trimmed_r1, r2=TrimReads.trimmed_r2,
      gbz=select_first([graph_gbz]), dist=select_first([graph_dist]),
      minidx=select_first([graph_min]), zipcodes=select_first([graph_zipcodes]),
      sample=sample, docker_image=select_first([graph_docker]) }
    call MappingStatistics { input: bam=MapLinear.bam, bai=MapLinear.bai, gam=MapGraph.gam,
      sample=sample, docker_image=select_first([graph_docker]) }
    call CallGraph { input: gam=MapGraph.gam, gbz=select_first([graph_gbz]),
      sample=sample, docker_image=select_first([graph_docker]) }
    call CallLinear { input: bam=MapLinear.bam, bai=MapLinear.bai,
      ref=select_first([reference_fasta]), fai=select_first([reference_fai]),
      docker_image=select_first([bcftools_docker]) }
    if (compare_variants) {
      call CompareVariants { input: graph_vcf=CallGraph.filtered_vcf,
        linear_vcf=CallLinear.filtered_vcf, docker_image=select_first([bcftools_docker]) }
    }
  }

  if (run_nanopore) {
    call NanoFilterLongReads { input: reads=select_first([nanopore_reads_fastq_gz]), docker_image=select_first([filtlong_docker]) }
    call NanoLongReadQC { input: reads=NanoFilterLongReads.filtered, docker_image=select_first([nanoplot_docker]) }
    call NanoMapGraph { input: reads=NanoFilterLongReads.filtered, gfa=select_first([nanopore_graph_gfa]), docker_image=select_first([graphaligner_docker]) }
    call NanoMapLinear { input: reads=NanoFilterLongReads.filtered, ref=select_first([nanopore_reference_fasta]), docker_image=select_first([minimap2_samtools_docker]) }
    call NanoMappingStatistics { input: gam=NanoMapGraph.gam, bam=NanoMapLinear.bam,
      graph_gbz=select_first([nanopore_graph_gbz]), docker_image=select_first([vg_bcftools_docker]) }
    call NanoCallGraph { input: gam=NanoMapGraph.gam, gbz=select_first([nanopore_graph_gbz]), sample=nanopore_sample, docker_image=select_first([vg_bcftools_docker]) }
    call NanoCallLinear { input: bam=NanoMapLinear.bam, bai=NanoMapLinear.bai,
      ref=select_first([nanopore_reference_fasta]), docker_image=select_first([nanopore_bcftools_docker]) }
    call NanoCompareVariantCounts { input: graph_vcf=NanoCallGraph.filtered,
      linear_vcf=NanoCallLinear.filtered, docker_image=select_first([nanopore_bcftools_docker]) }
  }

  output {
    File? illumina_raw_multiqc = RawQC.multiqc_html
    File? illumina_trimmed_r1 = TrimReads.trimmed_r1
    File? illumina_trimmed_r2 = TrimReads.trimmed_r2
    File? illumina_fastp_json = TrimReads.report_json
    File? illumina_trimmed_multiqc = TrimmedQC.multiqc_html
    File? illumina_linear_bam = MapLinear.bam
    File? illumina_graph_gam = MapGraph.gam
    File? illumina_mapping_stats = MappingStatistics.summary
    File? illumina_graph_vcf = CallGraph.filtered_vcf
    File? illumina_linear_vcf = CallLinear.filtered_vcf
    File? illumina_comparison_stats = CompareVariants.summary

    File? nanopore_filtered_reads = NanoFilterLongReads.filtered
    File? nanopore_qc_summary = NanoLongReadQC.summary
    File? nanopore_graph_gam = NanoMapGraph.gam
    File? nanopore_linear_bam = NanoMapLinear.bam
    File? nanopore_mapping_stats = NanoMappingStatistics.summary
    File? nanopore_graph_filtered_vcf = NanoCallGraph.filtered
    File? nanopore_linear_filtered_vcf = NanoCallLinear.filtered
    File? nanopore_variant_counts = NanoCompareVariantCounts.report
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

task NanoFilterLongReads {
  input { File reads; String docker_image }
  command <<<
    set -euo pipefail
    filtlong --min_length 1000 "~{reads}" | gzip -c > filtered.fastq.gz
  >>>
  output { File filtered = "filtered.fastq.gz" }
  runtime { docker: docker_image; cpu: 4; memory: "8 GB"; disks: "local-disk 100 HDD" }
}

task NanoLongReadQC {
  input { File reads; String docker_image }
  command <<<
    set -euo pipefail
    mkdir -p plots
    NanoPlot --fastq "~{reads}" --outdir plots --threads 4 --no_static
  >>>
  output { File summary = "plots/NanoStats.txt" }
  runtime { docker: docker_image; cpu: 4; memory: "12 GB"; disks: "local-disk 100 HDD" }
}

task NanoMapGraph {
  input { File reads; File gfa; String docker_image }
  command <<<
    set -euo pipefail
    GraphAligner -g "~{gfa}" -f "~{reads}" -x vg -t 8 -a aligned.gam
  >>>
  output { File gam = "aligned.gam" }
  runtime { docker: docker_image; cpu: 8; memory: "64 GB"; disks: "local-disk 200 HDD" }
}

task NanoMapLinear {
  input { File reads; File ref; String docker_image }
  command <<<
    set -euo pipefail
    minimap2 -ax map-ont -t 8 "~{ref}" "~{reads}" | samtools sort -@ 8 -o aligned.bam -
    samtools index aligned.bam
  >>>
  output { File bam = "aligned.bam"; File bai = "aligned.bam.bai" }
  runtime { docker: docker_image; cpu: 8; memory: "32 GB"; disks: "local-disk 150 HDD" }
}

task NanoMappingStatistics {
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

task NanoCallGraph {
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

task NanoCallLinear {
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

task NanoCompareVariantCounts {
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
