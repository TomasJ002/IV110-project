# Terra — unified Illumina and Nanopore WDL

`arabidopsis_reads.wdl` now defines **one** `ArabidopsisReadAnalysis` workflow with two conditional branches controlled by `run_illumina` (default true) and `run_nanopore` (default false). You may select either or both. Each branch has separate input data and tool-container parameters. The WDL expects prebuilt graph/index inputs.

The Illumina branch includes raw FastQC/MultiQC, fastp trimming, trimmed QC, graph/linear alignment, mapping statistics, graph/linear variant calling and an optional count comparison. The Nanopore branch includes Filtlong, NanoPlot, GraphAligner/minimap2, statistics, vg/bcftools calling and aggregate count comparison.

**Status:** development draft only. Container image strings must be pinned and verified; Cromwell/Terra execution has not been tested. Graph/linear exact VCF intersection is deliberately not attempted; coordinate conventions must be validated first. Graph construction/assembly QC are not yet cloud-portable stages.
