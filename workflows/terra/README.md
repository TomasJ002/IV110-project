# Terra / WDL Illumina port

`arabidopsis_reads.wdl` now declares raw FastQC/MultiQC, fastp trimming,
trimmed QC, independent graph and linear mapping, mapping statistics, graph
`vg pack`/`vg call` and linear `bcftools` variants, and optional count comparison.
Input FASTQs, reference/indices, graph/indices and container images are required.

**Not validated on Terra.** Container images in the JSON template are
placeholders. Verify images include the commands required in every WDL task;
particularly `vg`, `bcftools`, `bgzip`, `samtools` and Python for mixed tasks.
The graph calls are *not* automatically renamed/normalized into linear
reference coordinates. As a result, `CompareVariants` reports counts rather
than claiming coordinate-level concordance. Porting the full graph-VCF
harmonization logic from source script `05a` is still required.

The WDL reproduces the six processing stages at a high level but is **not**
scientifically equivalent to every QC and statistical detail in the original
PBS scripts. Run `miniwdl check workflows/terra/arabidopsis_reads.wdl` and
then a small Terra test before using these results in a report.

### Nanopore WDL draft

`arabidopsis_nanopore.wdl` is a separate ONT graph-versus-linear comparison workflow. Containers must supply NanoPlot, Filtlong, GraphAligner, minimap2+samtools, vg+bcftools, and bcftools+samtools, as appropriate. The WDL has not been validated in Terra. See `docs/nanopore-workflow.md`.
