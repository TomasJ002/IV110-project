version 1.0

# Cloud-compatible subset of the original Illumina workflow.
# Pangenome construction is excluded until a tested Cactus/PGGB image and
# cloud resource strategy are supplied. Graph alignment accepts prebuilt indexes.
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
    String fastp_docker = "quay.io/biocontainers/fastp:1.0.1--h125f33a_0"
    String mapping_docker
    String graph_docker
    String bcftools_docker
  }
  call TrimReads { input: r1=reads_1, r2=reads_2, sample=sample, docker_image=fastp_docker }
  call MapLinear { input: r1=TrimReads.trimmed_r1, r2=TrimReads.trimmed_r2,
    ref=reference_fasta, fai=reference_fai, amb=bwa_amb, ann=bwa_ann, bwt=bwa_bwt,
    pac=bwa_pac, sa=bwa_sa, sample=sample, docker_image=mapping_docker }
  call MapGraph { input: r1=TrimReads.trimmed_r1, r2=TrimReads.trimmed_r2,
    gbz=graph_gbz, dist=graph_dist, minidx=graph_min, zipcodes=graph_zipcodes,
    sample=sample, docker_image=graph_docker }
  call CallLinear { input: bam=MapLinear.bam, bai=MapLinear.bai, ref=reference_fasta,
    fai=reference_fai, sample=sample, docker_image=bcftools_docker }
  output {
    File trimmed_r1 = TrimReads.trimmed_r1
    File trimmed_r2 = TrimReads.trimmed_r2
    File fastp_json = TrimReads.report_json
    File fastp_html = TrimReads.report_html
    File aligned_bam = MapLinear.bam
    File aligned_bam_index = MapLinear.bai
    File graph_gam = MapGraph.gam
    File linear_variants = CallLinear.vcf
    File linear_variants_index = CallLinear.vcf_index
  }
}

task TrimReads {
  input { File r1; File r2; String sample; String docker_image }
  command <<<
    set -euo pipefail
    fastp -i "~{r1}" -I "~{r2}" -o "~{sample}_1_trimmed.fastq.gz" -O "~{sample}_2_trimmed.fastq.gz" \
      --detect_adapter_for_pe --trim_poly_g --qualified_quality_phred 20 --length_required 30 \
      --cut_tail --cut_tail_mean_quality 30 --average_qual 30 --thread 4 \
      --html report.html --json report.json
  >>>
  output {
    File trimmed_r1 = "~{sample}_1_trimmed.fastq.gz"
    File trimmed_r2 = "~{sample}_2_trimmed.fastq.gz"
    File report_html = "report.html"
    File report_json = "report.json"
  }
  runtime { docker: docker_image; cpu: 4; memory: "8 GB"; disks: "local-disk 100 HDD" }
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
    bwa mem -t 8 -R '@RG\tID:~{sample}\tSM:~{sample}\tPL:ILLUMINA' ref.fa "~{r1}" "~{r2}" | \
      samtools sort -@ 8 -o aligned.bam -
    samtools index -@ 8 aligned.bam
  >>>
  output { File bam = "aligned.bam"; File bai = "aligned.bam.bai" }
  runtime { docker: docker_image; cpu: 8; memory: "32 GB"; disks: "local-disk 150 HDD" }
}

task MapGraph {
  input {
    File r1; File r2; File gbz; File dist; File minidx; File zipcodes
    String sample; String docker_image
  }
  command <<<
    set -euo pipefail
    vg giraffe -Z "~{gbz}" -d "~{dist}" -m "~{minidx}" -z "~{zipcodes}" \
      -f "~{r1}" -f "~{r2}" -t 8 > "~{sample}.gam"
  >>>
  output { File gam = "~{sample}.gam" }
  runtime { docker: docker_image; cpu: 8; memory: "64 GB"; disks: "local-disk 150 HDD" }
}

task CallLinear {
  input { File bam; File bai; File ref; File fai; String sample; String docker_image }
  command <<<
    set -euo pipefail
    ln -s "~{ref}" ref.fa
    ln -s "~{fai}" ref.fa.fai
    ln -s "~{bam}" aligned.bam
    ln -s "~{bai}" aligned.bam.bai
    bcftools mpileup --threads 4 -Ou -f ref.fa -a FORMAT/DP,FORMAT/AD aligned.bam | \
      bcftools call --threads 4 -mv -Ou | \
      bcftools norm --threads 4 -m -any --check-ref s -f ref.fa -Oz -o calls.vcf.gz
    bcftools index -t calls.vcf.gz
  >>>
  output { File vcf = "calls.vcf.gz"; File vcf_index = "calls.vcf.gz.tbi" }
  runtime { docker: docker_image; cpu: 4; memory: "16 GB"; disks: "local-disk 150 HDD" }
}
