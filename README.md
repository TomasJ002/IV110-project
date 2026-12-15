# IV110 — *Arabidopsis thaliana* Pangenome Project

**Course:** IV110/E4014 — Pangenomes (Autumn 2026)  
**Team:** Filip Bartek, Natália Hanuljaková, Tomáš Júda, Pavlína Prombergerová

This repository contains the selected analysis scripts and three workflow implementations for a course project constructing and characterizing an *Arabidopsis thaliana* pangenome. We analyze eight published assemblies (Col-0, Can-0, Tac-0, Neo-6, Lerik1-7, KER5, UKID93, and IP-Pal0), compare pangenome graphs, and evaluate Illumina short-read and Oxford Nanopore long-read mapping and variant analysis against graph and linear references.

## Repository layout

```text
scripts/
  assembly_qc/                  QUAST and Compleasm
  graph_construction/           Minigraph-Cactus, PGGB, indexing
  graph_analysis/               Graph statistics and comparisons
  read_processing/
    illumina/                   Short-read QC and trimming
    nanopore/                   Long-read QC and filtering
  read_mapping/
    illumina/                   Graph and linear short-read alignment
    nanopore/                   Graph and linear long-read alignment
  variant_analysis/
    illumina/                   Short-read variant calling and comparison
    nanopore/                   Long-read variant calling and filtering
  MANIFEST.csv                  Original paths and file checksums
workflows/
  metacentrum/                  PBS/Torque submission orchestrator
  terra/                        WDL 1.0 workflow draft
  galaxy/                       Galaxy Format2 workflow scaffold
docs/
  illumina-workflow.md          Confirmed Illumina stage order
  workflow-map.md              Project workflow overview
  script-selection.md          Curated source selection
  nanopore-workflow.md         Nanopore pipeline integration and blockers
tests/
  check_repository.py          Source integrity validation
  check_nanopore_workflows.py   Static ONT dependency verification
```

## Confirmed Illumina analysis sequence

The following original scripts define the short-read workflow. They are preserved unchanged under `scripts/`.

1. **Raw read quality control:** `01_short_read_qc.sh` (FastQC / MultiQC).
2. **Trimming and post-trimming QC:** `02_short_read_trim_qc.sh` (fastp and QC).
3. **Parallel alignment:** `03a_short_read_map_pangenome.sh` (graph) and `03b_short_read_map_linear.sh` (linear reference).
4. **Mapping statistics:** `04_short_read_mapping_stats.sh`, after both alignments.
5. **Parallel variant calling:** `05a_short_read_variant_call_pangenome.sh` (graph) and `05b_short_read_variant_call_linear.sh` (linear reference), each depending on its corresponding alignment.

`06_short_read_variant_comparison.sh` is available as an optional final comparison step after both variant calls. A prebuilt pangenome graph and its indexes are required for graph alignment.

## Platform-specific workflows

| Platform | Location | Implementation status |
| --- | --- | --- |
| **MetaCentrum** | [`workflows/metacentrum/`](workflows/metacentrum/) | PBS/Torque orchestrator for original scripts; syntax/integrity checked, cluster execution not yet validated. |
| **Terra** | [`workflows/terra/`](workflows/terra/) | WDL port of the Illumina analysis stages; containers and scientific equivalence require validation. |
| **Galaxy** | [`workflows/galaxy/`](workflows/galaxy/) | Galaxy Format2 scaffold; requires instance-specific tools and input/output wiring before import and execution. |

**These three implementations are not yet end-to-end validated or fully functionally equivalent.** The repository also contains original long-read and graph-construction scripts that are not necessarily incorporated into the Terra and Galaxy ports yet.

### MetaCentrum dry run

From the repository root, with the original project dataset and software available at the specified path:

```bash
python3 workflows/metacentrum/submit.py \
  --illumina-only \
  --project /storage/plzen1/home/pavlinap/tymovy_projekt
```

This prints the planned submissions rather than running jobs. **Review the plan and all hardcoded paths before using `--submit`.** Consult [`workflows/metacentrum/README.md`](workflows/metacentrum/README.md) for additional prerequisites.

### Terra and Galaxy

Consult [`workflows/terra/README.md`](workflows/terra/README.md) and [`workflows/galaxy/README.md`](workflows/galaxy/README.md). Input datasets, indexes, compatible container images, or tool wrappers are not bundled in this repository. Test with small datasets before interpreting outputs scientifically.

## Reproducibility and data

This repository contains **30 selected scientific source scripts**, curated from a larger project export. Original script contents were retained, and `scripts/MANIFEST.csv` records paths and SHA-256 checksums. Verify source integrity using:

```bash
python3 tests/check_repository.py
```

Genome assemblies, FASTQ reads, alignments, graph indexes, generated results, binary tools, and credentials are **not included**. Some source scripts reference the original MetaCentrum project filesystem and environment. The source manifest establishes provenance; it does not by itself guarantee portability.

## Team contributions

- **Filip Bartek:** Pangenome construction, characterization, genomic variation, and alternative reference-backbone comparisons.
- **Pavlína Prombergerová and Natália Hanuljaková:** Read QC, preprocessing, alignment, variant calling, and sequencing-data assessment.
- **Tomáš Júda:** Environment maintenance, assembly QC with QUAST and Compleasm, workflow integration, and report preparation.

## Nanopore script update (15 December 2026)

Three further MetaCentrum source scripts have been incorporated (33 curated scripts total). They are not yet connected to the workflow engines. See [Nanopore integration audit](docs/nanopore-update.md) for known issues and prerequisites.

## Nanopore workflow update (15 December 2026)

The Nanopore branch is now **represented separately for all three platforms**:

- [MetaCentrum orchestrator](workflows/metacentrum/submit.py): `--nanopore-only` produces a dependency-aware dry-run plan, but submission is blocked until legacy GAM-path and cleanup defects are fixed.

See [Nanopore integration and blockers](docs/nanopore-workflow.md). **Neither Terra nor Galaxy Nanopore adaptation has been run end-to-end.** No Nanopore run should be submitted using the uncorrected original MetaCentrum sources.

## Unified workflow entry points

Each platform now has **one main workflow** with Illumina and Nanopore branches: `workflows/metacentrum/submit.py`, `workflows/terra/arabidopsis_reads.wdl`, and `workflows/galaxy/arabidopsis_workflow.gxwf.yml`. Terra branch toggles: `run_illumina`, `run_nanopore`. The three platform workflows are not yet scientifically or production validated.
