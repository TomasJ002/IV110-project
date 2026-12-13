# Three-platform workflow scope and provenance

30 curated original scripts are copied unchanged under English-language `scripts/` directories (see `scripts/MANIFEST.csv`). They were **not** designed as a single portable workflow: many assume a specific HPC account, fixed read identifiers, local datasets, scratch directories, and a shared `.venv`. The workflow stages below are derived from the scripts' content and filenames; a filename alone does not establish that the stage was validated.

## Global DAG (target architecture)

```mermaid
flowchart TD
  A[8 assembly FASTAs] --> QC[QUAST + Compleasm]
  QC --> NC[Minigraph-Cactus: Col0 and reference alternatives]
  QC --> PG[PGGB per Chr1–Chr5; combine]
  NC --> GST[Graph stats and comparison]
  PG --> GST
  I[Illumina paired-end FASTQ] --> IQ[FastQC + fastp + FastQC]
  N[Nanopore FASTQ] --> NQ[NanoPlot + Filtlong]
  IQ --> GL[vg Giraffe graph mapping]
  IQ --> LL[BWA-MEM linear mapping]
  NC --> GL
  NC --> GVC[vg pack + call]
  GL --> GVC
  LL --> LVC[bcftools mpileup/call/norm]
  GVC --> COMP[Variant concordance, statistics, figures]
  LVC --> COMP
  NQ --> NGL[GraphAligner / graph long-read mapping]
  NQ --> NLL[minimap2 linear mapping]
  NC --> NGL
  NGL --> NVC[Long-read graph variant analysis]
  NLL --> NLC[Long-read linear variant analysis]
  NVC --> COMP
  NLC --> COMP
```

## Current coverage

| Stage | MetaCentrum PBS orchestration | Terra WDL | Galaxy Format2 |
| --- | --- | --- | --- |
| Assembly QC | `qc.sh` submitted with dependencies | Not yet ported | Not yet ported |
| Cactus graph | `pangenome_ref.sh` | Prebuilt graph input only | Not yet ported |
| PGGB | Optional per chromosome + combine | Not yet ported | Not yet ported |
| Illumina QC / trimming | Original scripts 01/02 | `fastp` trimming; no FastQC | Draft FastQC+fastp |
| Graph alignment | Original script 03a | `vg giraffe` against prebuilt indexes | Not yet ported |
| Linear alignment | Original script 03b | BWA-MEM + SAMtools | Not yet ported |
| Graph variants | Original script 05a | Not yet ported | Not yet ported |
| Linear variants | Original script 05b | bcftools mpileup/call/norm | Not yet ported |
| Variant comparison | Original script 06 | Not yet ported | Not yet ported |
| Long reads | Original scripts retained; not automatically scheduled | Not yet ported | Not yet ported |

## Hardcoded input checks before large runs

- `Col0_nuclear.fna`: verify chromosome naming, ploidy, that all indexes were produced from precisely this FASTA and that `.fai` matches it.
- Minigraph-Cactus produced filename conventions: `athal.gbz`, `athal.dist`, `athal.shortread.withzip.min`, `athal.shortread.zipcodes`.
- `03a_short_read_map_pangenome.sh` refers to `pangenome_ref_Col0`, while `graph_stats.sh` may use `pangenome` unless PG override supplied.
- `SRR33482131` is the hardcoded Illumina identifier. Input data must exist in the exact paths expected by original scripts.
- Nanopore filtering, container paths and `filtlong1` / `filtlong2` need reconciliation before orchestration.
- Older and explicitly broken variants are excluded from this curated package; the historical export retains them.
- Underlying genome preparations (removal of organelle scaffolds and chromosome renaming) should be recorded with checksums; corresponding graph statistics/variant results can change with reference and graph-construction parameters.

## Acceptance criteria for future production release

1. Small-data integration test for each native engine and reference build.
2. All runtime images/version hashes fixed and documented; verify PBS job resources.
3. File-level provenance, pipeline DAG, standardized outputs and checksums.
4. A baseline dataset with expected FASTQ read counts, BAM mapped counts, and VCF record counts.
5. Consistency check for graph and linear reference chromosome labels and coordinate systems.
6. No credentials in the repository; no `chmod 777` requirements for execution.
