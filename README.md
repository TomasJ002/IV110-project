# IV110 — Arabidopsis thaliana pangenome workflows

A curated collection of **30 relevant original scientific scripts**, grouped under English-language directories, plus three platform-specific workflow foundations. The selected original script contents have not been modified. Folder names are English; original script filenames remain unchanged to preserve provenance and cross-references.

## Repository structure

```text
scripts/
  assembly_qc/
  graph_construction/
  graph_analysis/
  read_processing/illumina/
  read_processing/nanopore/
  read_mapping/illumina/
  read_mapping/nanopore/
  variant_analysis/illumina/
  variant_analysis/nanopore/
  MANIFEST.csv
workflows/
  metacentrum/       # PBS/Torque job-dependency orchestration
  terra/             # WDL draft
  galaxy/            # Galaxy Format2 draft
docs/
  workflow-map.md
  script-selection.md
tests/
  check_repository.py
```

### Scope

- Eight *Arabidopsis thaliana* assemblies; Minigraph-Cactus and PGGB; assembly QC and graph comparison.
- Illumina and ONT QC, graph/linear mapping, variant calling and comparison.
- Script content is maintained as-is: several scripts depend on the original MetaCentrum dataset paths, `.venv`, and scratch storage.
- The three workflows are **not yet production-validated or feature-equivalent**. Terra and Galaxy require further porting, tool/container configuration, and execution tests.
- No assemblies, FASTQ, BAM, GAM, indexes, binary environments, credentials or generated datasets are included.

Run `python3 tests/check_repository.py` for an offline integrity check. Run the MetaCentrum orchestrator **without** `--submit` first; read the per-platform READMEs before attempting paid or HPC execution.

The `scripts/MANIFEST.csv` maps current paths to original archive paths and includes SHA-256 checksums. See `docs/script-selection.md` for inclusions and exclusions.
