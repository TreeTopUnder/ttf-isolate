# Databases

Every production database is a **versioned tar.gz** on S3. The pipeline unpacks it with `nf-core/untar` (do not pre-unpack on S3).

Pattern:

```
s3://codonyat/refdb/public/<db>/<version>/<file>.tar.gz
```

HTTPS mirror (when published): `https://refdb.treetopunder.com/<db>/<version>/`.

Package a local copy (no S3 upload) with:

```bash
nextflow run . --build_dbs --build_dbs_outdir ./refdb
# or
bin/build_dbs.py --outdir ./refdb --dry-run
bin/build_dbs.py --outdir ./refdb --only kraken2,checkm2,bakta_light,amrfinderplus
```

Each archive is written next to an `<file>.tar.gz.md5` sidecar (`md5sum` format: `<digest>  <filename>`).

`-profile test` points the default-run DB params at tiny fixture tar.gz files under `tests/fixtures/dbs/` so CI stays offline. A CheckM2 stub archive is included for `--skip_checkm2 false` tests; it is not staged on the default (skipped) path.

The default isolate run needs Kraken 2, Bakta, and AMRFinderPlus. CheckM2 is optional and not part of that set.

## Kraken 2 Standard-16

| | |
|---|---|
| Param | `--kraken2_db` |
| Default | `s3://codonyat/refdb/public/kraken2/k2_standard_16_GB_20261022/k2_standard_16_GB_20261022.tar.gz` |
| Source | https://genome-idx.s3.amazonaws.com/kraken/k2_standard_16_GB_20261022.tar.gz |
| Version | `k2_standard_16_GB_20261022` (Ben Langmead genome indexes, 2026-10-22) |
| Licence | Kraken 2 is MIT. Indexed RefSeq/UniVec sequences retain NCBI licences. |
| Refresh | Follow new Standard-16 builds on https://benlangmead.github.io/aws-indexes/k2 (typically a few times per year). Pin a dated archive; do not float `latest`. |
| Notes | Capped ~16 GB index. Pipeline runs Kraken 2 with `--memory-mapping` so the index is not fully loaded into RAM. Routed to `--large_queue`. |

## CheckM2 (optional)

CheckM2 is **not** part of the default database set. `--skip_checkm2` defaults to `true`, and `--checkm2_db` defaults to unset so the archive is not staged. Enable with `--skip_checkm2 false --checkm2_db <tar.gz>`. CHECKM2 runs only when both are satisfied.

| | |
|---|---|
| Param | `--checkm2_db` (with `--skip_checkm2 false`) |
| Default | unset (skipped) |
| Recommended | `s3://codonyat/refdb/public/checkm2/1.1.0/checkm2-1.1.0.tar.gz` |
| Source | https://zenodo.org/records/14897628/files/checkm2_database.tar.gz?download=1 (DOI [10.5281/zenodo.14897628](https://doi.org/10.5281/zenodo.14897628)) |
| Version | `1.1.0` (CheckM2 Diamond uniref100.KO database packaged with the 1.1.0 release) |
| Licence | CC-BY-4.0 (Zenodo record) |
| Refresh | When CheckM2 releases a new Diamond database on Zenodo. Current helper pins record `14897628`. |
| Notes | The pipeline locates the `.dmnd` file inside the unpacked tree and sets `CHECKM2DB` (skips CheckM2's hardcoded checksum, which also allows the CI stub DB). All isolates in a run are collected into one CheckM2 task. Routed to `--large_queue`. When skipped, `isolate_summary.tsv` still has `checkm2_completeness` and `checkm2_contamination` as `NA`. |

## Bakta

| | |
|---|---|
| Params | `--bakta_db` (light, default), `--bakta_db_full` (full), `--bakta_db_type` `light` \| `full` |
| Default light | `s3://codonyat/refdb/public/bakta/6.0/bakta-light-6.0.tar.gz` |
| Default full | `s3://codonyat/refdb/public/bakta/6.0/bakta-full-6.0.tar.gz` |
| Source light | https://zenodo.org/records/14916843/files/db-light.tar.xz?download=1 |
| Source full | https://zenodo.org/records/14916843/files/db.tar.gz?download=1 |
| Version | Bakta DB `6.0` (Zenodo [10.5281/zenodo.14916843](https://doi.org/10.5281/zenodo.14916843)) |
| Licence | CC-BY-NC 4.0 (Bakta database). The Bakta software is GPL-3.0. |
| Refresh | New Bakta DB versions are published on Zenodo with the software. Re-pack `db-light.tar.xz` as gzip (`build_dbs.py` does this) so `nf-core/untar` does not need xz. |
| Notes | Light DB is the MVP default. Routed to `--large_queue`. Per-sample (Bakta CLI is one genome). |

## AMRFinderPlus

| | |
|---|---|
| Param | `--amrfinder_db` |
| Default | `s3://codonyat/refdb/public/amrfinderplus/2026-10-29.1/amrfinderplus-2026-10-29.1.tar.gz` |
| Source | https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/ (pin a dated snapshot when packaging) |
| Version | `2026-10-29.1` |
| Licence | NCBI public domain / US government work. AMRFinderPlus software is Apache-2.0. |
| Refresh | NCBI updates this database frequently (often weekly). Re-pack a dated snapshot; do not float `latest` in production params. |
| Notes | `--organism` is set from `assets/species_map.tsv` when the species is known. The nf-core module accepts an unpacked directory or a `.gz` archive; this pipeline always untars first. |

## Species map (not a sequence DB)

`assets/species_map.tsv` columns: `species`, `amrfinder_organism`, `mlst_scheme`.

Used after the Kraken 2 gate to set AMRFinderPlus `--organism` and optional `mlst --scheme`. Unknown species leave both empty (mlst auto-detects the scheme; AMRFinderPlus runs without `--organism`).
