# Changelog

All notable changes to `ttf-isolate` are documented in this file.

## [0.1.0] - 2026-11-29

### Added

- Phase 1 MVP: Illumina paired-end bacterial isolate WGS on TreeTopFlow (AWS Batch).
- Per isolate: fastp, Shovill, QUAST, CheckM2, Kraken2 species/contamination gate, Bakta, mlst, AMRFinderPlus, hAMRonization, MultiQC.
- Versioned tar.gz databases unpacked by the pipeline (`--amrfinder_db`, `--bakta_db` / `--bakta_db_full`, `--checkm2_db`, `--kraken2_db`).
- `assets/species_map.tsv` maps species to AMRFinderPlus `--organism` and mlst scheme.
- Stable outputs: `results/isolate_summary.tsv`, `results/amr.tsv`, JSON Schemas, MultiQC.
- `--build_dbs` helper packs upstream databases into the S3 tar.gz layout with md5 sidecars (local only; does not upload).
- Test profile, stub binaries, tiny fixture databases, nf-test, and GitHub CI stub-run.
