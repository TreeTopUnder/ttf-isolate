# Changelog

All notable changes to `ttf-isolate` are documented in this file.

## [0.2.3] - 2026-12-03

### Fixed

- AWS Batch no longer fails at `TTF_ISOLATE:AMRFINDERPLUS_RUN` for *Listeria monocytogenes* with exit 1 because `--organism Listeria_monocytogenes` is not in AMRFinderPlus's allowed organism list. `--organism` is now passed only for names in the pinned AMRFinderPlus 4.2.7 / database 2026-10-29.1 `amrfinder --list_organisms` set (`assets/amrfinder_organisms.txt`, from NCBI `taxgroup.tsv`). Unsupported species (including *Listeria monocytogenes* and *Mycobacterium tuberculosis*) leave `amrfinder_organism` empty so the nf-core module omits `--organism` and still reports acquired AMR genes. Unit tests fail if a species-map organism is not in that verified set.

## [0.2.2] - 2026-11-29

### Fixed

- AWS Batch no longer fails at `TTF_ISOLATE:STAGE_ASSEMBLY` with "Invalid AWS Batch job definition -- provide a Docker image name or a Batch job definition name". Local helpers `STAGE_ASSEMBLY`, `PARSE_KRAKEN2`, `COLLATE_TYPING`, `COLLATE_ISOLATE_SUMMARY`, `AMR_ADD_SAMPLE`, `DUMP_VERSIONS`, and `BUILD_DBS` now declare pinned Seqera community containers (coreutils for the shell copy step; Python 3.12.2 for the stdlib helper scripts and `build_dbs.py`).
- Unit tests fail if any process under `modules/` lacks a `container` directive.

## [0.2.1] - 2026-11-29

### Changed

- Rename `--kraken2_db` to `--kraken2_db_tar`. TreeTopFlow strips a param named `kraken2_db` for non-codonyat pipelines, and the shared launcher `-c` config sets `params.kraken2_db` to an old directory. The pipeline ignores `params.kraken2_db` (no fallback) and uses `--kraken2_db_tar` with the same default Standard-16 tar.gz. Warns if `params.kraken2_db` is set and `--kraken2_db_tar` is not.

## [0.2.0] - 2026-11-29

### Added

- Phase 2 species-specific typing. Species comes from the samplesheet `species` column when given, otherwise from the Kraken 2 gate.
- `assets/species_map.tsv` now maps species → AMRFinder organism, mlst scheme, serotyper, and cgMLST scheme.
- Serotyping (matching species only): LisSero (Listeria), SISTR + SeqSero2 (Salmonella), ECTyper (E. coli), Kleborate K/O loci and virulence (Klebsiella pneumoniae). nf-core modules.
- chewBBACA AlleleCall cgMLST for Listeria cgMLST1748 (Pasteur/Moura) and Salmonella Enterobase-style cgMLST v2. Scheme params `--cgmlst_listeria` and `--cgmlst_salmonella` default to unset (bring your own; Pasteur BIGSdb / EnteroBase terms).
- Stable typing outputs: `results/typing/serotype.tsv`, `results/typing/cgmlst_alleles.tsv`, `results/typing/cgmlst_summary.tsv` plus JSON Schemas.
- Additive `serotype` and `cgmlst_completeness` columns on `isolate_summary.tsv`.
- Skip flags: `--skip_lissero`, `--skip_sistr`, `--skip_seqsero2`, `--skip_ectyper`, `--skip_kleborate`, `--skip_cgmlst`.
- `bin/build_dbs.py` packs chewBBACA schemes (local only; does not upload to S3).
- Stub binaries and tiny fixture schemes so CI stays offline.

### Fixed

- Correct the Bakta database 6.0 licence to CC-BY 4.0 (Zenodo 10.5281/zenodo.14916843 was documented as CC-BY-NC). Add a licence/attribution table in `docs/databases.md`.
- AMRFinderPlus software and database are public domain (US Government work, NCBI), not Apache-2.0.
- `bin/build_dbs.py` mirrors the pinned NCBI AMRFinderPlus folder `database/<major>/<version>/` (not `latest/`) and downloads only relative file links, so the HHS footer URL is not fetched. The packer then runs `amrfinder_index` so the archive includes BLAST and HMM indexes.
- INDEX_AMRFINDER indexes an unpacked AMRFinderPlus DB when BLAST/HMM indexes are missing, so a raw NCBI layout still runs.
- Default v0.2.0 run does not stage unpublished chewBBACA scheme archives. `--cgmlst_listeria` and `--cgmlst_salmonella` default to unset; chewBBACA is skipped per species with a warning and typing TSV cgMLST columns as `NA`.
- `UNTAR_KRAKEN2` routes to `--large_queue` with 16 GB RAM and 80 GB disk for the ~12 GB Standard-16 archive.
- `--bakta_db_full` defaults to unset (the published `bakta-full-6.0.tar.gz` path does not exist). Bring your own if `--bakta_db_type full`.
- `--build_dbs` and `--build_dbs_only` are `hidden` in `nextflow_schema.json` so they do not appear on the app parameter form.
- `bin/build_dbs.py` accepts `--only` (alias `--build_dbs_only`). Chewie-NS species/schema lookup parses JSON-LD `{type,value}` fields. Schema zips are fetched with `?request_type=download` (a bare `/zip` is a JSON list). Listeria matches Chewie-NS species 18 + schema name `cgMLST` and is packed as `cgMLST1748/moura2016` from the zip (not `DownloadSchema`, which crashes in chewBBACA 3.3.10). Salmonella is built from the public EnteroBase cgMLST v2 allele listing + `PrepExternalSchema` (Chewie-NS has only wgMLST). Each scheme archive includes the Prodigal `.trn`. PrepExternalSchema dropped loci are logged (`STMMW_11461` had 0 valid CDS).
- Pasteur BIGSdb (Listeria cgMLST1748) and EnteroBase (Salmonella cgMLST v2) schemes are academic-use; commercial use requires a licence from the provider. Both are bring-your-own.

### Notes

- Typing covers Listeria monocytogenes, Salmonella enterica, Escherichia coli, and Klebsiella pneumoniae. Enterobacter, Campylobacter, and S. aureus remain MLST/AMRFinderPlus-only.
- Species with no serotyper or cgMLST scheme pass through as `NA`. Unset `--cgmlst_listeria` / `--cgmlst_salmonella` also write `NA`.
- Typing does not depend on CheckM2. CheckM2 stays optional and off by default (`--skip_checkm2 true` from v0.1.1). The CheckM2 database is not provided by TreeTopFlow; bring your own if you enable it.

## [0.1.1] - 2026-11-29

### Changed

- CheckM2 is optional and off by default (`--skip_checkm2 true`). CHECKM2 runs only when `--skip_checkm2 false` and `--checkm2_db` is set.
- `--checkm2_db` defaults to unset so the CheckM2 archive is not staged on the default path.
- `isolate_summary.tsv` keeps `checkm2_completeness` and `checkm2_contamination`; both are `NA` when CheckM2 is skipped.

## [0.1.0] - 2026-11-29

### Added

- Phase 1 MVP: Illumina paired-end bacterial isolate WGS on TreeTopFlow (AWS Batch).
- Per isolate: fastp, Shovill, QUAST, CheckM2, Kraken2 species/contamination gate, Bakta, mlst, AMRFinderPlus, hAMRonization, MultiQC.
- Versioned tar.gz databases unpacked by the pipeline (`--amrfinder_db`, `--bakta_db` / `--bakta_db_full`, `--checkm2_db`, `--kraken2_db`).
- `assets/species_map.tsv` maps species to AMRFinderPlus `--organism` and mlst scheme.
- Stable outputs: `results/isolate_summary.tsv`, `results/amr.tsv`, JSON Schemas, MultiQC.
- `--build_dbs` helper packs upstream databases into the S3 tar.gz layout with md5 sidecars (local only; does not upload).
- Test profile, stub binaries, tiny fixture databases, nf-test, and GitHub CI stub-run.
