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
bin/build_dbs.py --outdir ./refdb --only kraken2,checkm2,bakta_light,amrfinderplus,chewbbaca_cgMLST1748,chewbbaca_enterobase_senterica
# --build_dbs_only is an alias of --only on bin/build_dbs.py (and the Nextflow param name)
```

Each archive is written next to an `<file>.tar.gz.md5` sidecar (`md5sum` format: `<digest>  <filename>`).

`-profile test` points the default-run DB params at tiny fixture tar.gz files under `tests/fixtures/dbs/` so CI stays offline. A CheckM2 stub archive is included for `--skip_checkm2 false` tests; it is not staged on the default (skipped) path.

The default isolate run needs Kraken 2, Bakta, and AMRFinderPlus. CheckM2 is optional and not part of that set.

## Licence / attribution

| Database | Licence | Source |
|---|---|---|
| Kraken 2 Standard-16 | Index files: no additional restrictions from the Ben Langmead index collection. Underlying NCBI RefSeq/UniVec sequences retain NCBI terms. Kraken 2 software is MIT. | https://benlangmead.github.io/aws-indexes/k2 ([data licensing](https://benlangmead.github.io/aws-indexes/licensing)) |
| Bakta DB 6.0 | CC-BY 4.0. Bakta software is GPL-3.0. Component databases bundled inside Bakta (for example VFDB, ISFinder) keep their own terms; see those sources. | https://doi.org/10.5281/zenodo.14916843 |
| NCBI AMRFinderPlus DB | Public domain (US Government work, NCBI). Covers software and database. | https://github.com/ncbi/amr/blob/master/LICENSE · https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/ |
| chewBBACA Listeria cgMLST1748 (Pasteur BIGSdb) | academic use; commercial use requires licence from provider. chewBBACA software is GPL-3.0. | https://bigsdb.pasteur.fr/policy |
| chewBBACA Salmonella cgMLST v2 (EnteroBase) | academic use; commercial use requires licence from provider. chewBBACA software is GPL-3.0. | https://enterobase.readthedocs.io/en/latest/enterobase-terms-of-use.html |
| CheckM2 Diamond DB (optional) | CC-BY 4.0. CheckM2 software is GPL-3.0. | https://doi.org/10.5281/zenodo.14897628 |

This summary is not legal advice. Check the linked source if you need a definitive statement.

## Kraken 2 Standard-16

| | |
|---|---|
| Param | `--kraken2_db_tar` |
| Default | `s3://codonyat/refdb/public/kraken2/k2_standard_16_GB_20261022/k2_standard_16_GB_20261022.tar.gz` |
| Source | https://genome-idx.s3.amazonaws.com/kraken/k2_standard_16_GB_20261022.tar.gz |
| Version | `k2_standard_16_GB_20261022` (Ben Langmead genome indexes, 2026-10-22) |
| Licence | Index files from the [Ben Langmead index collection](https://benlangmead.github.io/aws-indexes/k2) have no additional restrictions. Underlying NCBI RefSeq/UniVec sequences retain NCBI terms. Kraken 2 software is MIT. See [data licensing](https://benlangmead.github.io/aws-indexes/licensing). |
| Refresh | Follow new Standard-16 builds on https://benlangmead.github.io/aws-indexes/k2 (typically a few times per year). Pin a dated archive; do not float `latest`. |
| Notes | Named `--kraken2_db_tar` (not `--kraken2_db`) so TreeTopFlow does not strip it and the launcher-injected `params.kraken2_db` directory is ignored. Capped ~16 GB index. Pipeline runs Kraken 2 with `--memory-mapping` so the index is not fully loaded into RAM. `KRAKEN2` and `UNTAR_KRAKEN2` (the ~12 GB archive unpack) are routed to `--large_queue`. UNTAR_KRAKEN2 requests 16 GB RAM and 80 GB disk. |

## CheckM2 (optional)

CheckM2 is **not** part of the default database set and is **not provided by TreeTopFlow**. `--skip_checkm2` defaults to `true`, and `--checkm2_db` defaults to unset so nothing is staged. Bring your own CheckM2 Diamond tar.gz if you enable it with `--skip_checkm2 false --checkm2_db <tar.gz>`. CHECKM2 runs only when both are satisfied.

| | |
|---|---|
| Param | `--checkm2_db` (with `--skip_checkm2 false`) |
| Default | unset (skipped) |
| Provided by TreeTopFlow | No. Bring your own if you enable CheckM2. |
| Upstream source (for a local pack) | https://zenodo.org/records/14897628/files/checkm2_database.tar.gz?download=1 (DOI [10.5281/zenodo.14897628](https://doi.org/10.5281/zenodo.14897628)) |
| Version | CheckM2 Diamond uniref100.KO, packaged with CheckM2 1.1.0 |
| Licence | CC-BY 4.0 (Zenodo record). CheckM2 software is GPL-3.0. |
| Notes | The pipeline locates the `.dmnd` file inside the unpacked tree and sets `CHECKM2DB` (skips CheckM2's hardcoded checksum, which also allows the CI stub DB). All isolates in a run are collected into one CheckM2 task. Routed to `--large_queue`. When skipped, `isolate_summary.tsv` still has `checkm2_completeness` and `checkm2_contamination` as `NA`. |

## Bakta

| | |
|---|---|
| Params | `--bakta_db` (light, default), `--bakta_db_full` (full), `--bakta_db_type` `light` \| `full` |
| Default light | `s3://codonyat/refdb/public/bakta/6.0/bakta-light-6.0.tar.gz` |
| Default full | unset. The full Bakta DB is not published by TreeTopFlow; bring your own if `--bakta_db_type full`. |
| Source light | https://zenodo.org/records/14916843/files/db-light.tar.xz?download=1 |
| Source full | https://zenodo.org/records/14916843/files/db.tar.gz?download=1 (pack locally; not staged unless `--bakta_db_full` is set) |
| Version | Bakta DB `6.0` (Zenodo [10.5281/zenodo.14916843](https://doi.org/10.5281/zenodo.14916843)) |
| Licence | CC-BY 4.0 (Bakta database, Zenodo [10.5281/zenodo.14916843](https://doi.org/10.5281/zenodo.14916843)). The Bakta software is GPL-3.0. Component databases bundled inside Bakta (for example VFDB, ISFinder) keep their own terms; see those sources. |
| Refresh | New Bakta DB versions are published on Zenodo with the software. Re-pack `db-light.tar.xz` as gzip (`build_dbs.py` does this) so `nf-core/untar` does not need xz. |
| Notes | Light DB is the MVP default. Routed to `--large_queue`. Per-sample (Bakta CLI is one genome). |

## AMRFinderPlus

| | |
|---|---|
| Param | `--amrfinder_db` |
| Default | `s3://codonyat/refdb/public/amrfinderplus/2026-10-29.1/amrfinderplus-2026-10-29.1.tar.gz` |
| Source | https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-10-29.1/ |
| Version | `2026-10-29.1` (AMRFinderPlus database major `4.2`, matching software 4.2.7) |
| Licence | Public domain (US Government work, NCBI). Covers software and database ([LICENSE](https://github.com/ncbi/amr/blob/master/LICENSE)). |
| Refresh | NCBI updates this database frequently (often weekly). Re-pack the dated folder `database/<major>/<version>/`; do not float `latest/` (that listing also includes an HHS footer link that is not a database file). |
| Notes | `--organism` is set from `assets/species_map.tsv` only when the mapped name is in the pinned AMRFinderPlus 4.2.7 / 2026-10-29.1 organism list (`assets/amrfinder_organisms.txt`, NCBI `taxgroup.tsv` / `amrfinder --list_organisms`). Unsupported species (e.g. *Listeria monocytogenes*) leave the field empty; the nf-core module then omits `--organism` and still reports acquired AMR genes. NCBI's version folder is raw (`AMR.LIB`, `AMRProt.fa`, `AMR_DNA-*.fa`, TSVs). `bin/build_dbs.py` downloads only relative files from that folder and runs `amrfinder_index` (fallback `amrfinder_update -d`) so the tar.gz ships BLAST (`AMRProt*.p*`, `AMR_DNA-*.n*`) and HMM (`AMR.LIB.h3*`) indexes. INDEX_AMRFINDER indexes an unpacked raw layout at runtime if those files are missing. The nf-core module accepts an unpacked directory or a `.gz` archive; this pipeline always untars first. |

## chewBBACA cgMLST schemes

chewBBACA cgMLST schemes are **not** part of the default database set. `--cgmlst_listeria` and `--cgmlst_salmonella` default to **unset** so nothing is staged. Both schemes are **bring-your-own** and subject to the provider's terms: Pasteur BIGSdb ([policy](https://bigsdb.pasteur.fr/policy)) for Listeria cgMLST1748, and EnteroBase ([terms of use](https://enterobase.readthedocs.io/en/latest/enterobase-terms-of-use.html)) for Salmonella cgMLST v2. Academic use; commercial use requires a licence from the provider. TreeTopFlow does not publish these archives.

When a scheme param is unset, that species is skipped (warning in the log) and typing TSV cgMLST columns are `NA`. `--skip_cgmlst` skips AlleleCall even when schemes are set.

Local pack layout (one top-level directory holding locus FASTAs, `short/`, the Prodigal `.trn`, `.schema_config`, and `.genes_list`, plus an `<file>.tar.gz.md5` sidecar):

```
chewbbaca/<scheme>/<version>/<file>.tar.gz
```

Package locally (does **not** upload to S3). `bin/build_dbs.py` accepts `--only` (`--build_dbs_only` is an alias):

```bash
bin/build_dbs.py --outdir ./refdb --dry-run --only chewbbaca_cgMLST1748,chewbbaca_enterobase_senterica
```

Listeria is packed from the Chewie-NS zip (`/species/{id}/schemas/{id}/zip?request_type=download`). chewBBACA 3.3.10 `DownloadSchema` crashes with `JSONDecodeError` on Chewie-NS JSON-LD, so the helper does not call it. Salmonella is packed from the public EnteroBase cgMLST v2 allele listing plus `chewie PrepExternalSchema` (Chewie-NS has only Salmonella **wgMLST**). The helper never writes to S3.

### Listeria monocytogenes cgMLST1748 (Pasteur / Moura)

| | |
|---|---|
| Param | `--cgmlst_listeria` |
| Default | unset (skipped). Bring your own scheme tar.gz. |
| Scheme key | `cgMLST1748` (in `assets/species_map.tsv`) |
| Version | `moura2016` — locus set from Moura et al. 2016 (1748 loci, Institut Pasteur BIGSdb-Lm). Allele content is the snapshot packed by `build_dbs.py`. |
| Source | Chewie-NS *Listeria monocytogenes* species **18**, schema **1**, name **`cgMLST`** (not `cgMLST1748`). Zip: `https://chewbbaca.online/api/NS/api/species/18/schemas/1/zip?request_type=download`. Packed as `cgMLST1748/moura2016` with `Listeria_monocytogenes.trn`. |
| Licence | academic use; commercial use requires licence from provider ([BIGSdb-Pasteur policy](https://bigsdb.pasteur.fr/policy)). chewBBACA software is GPL-3.0. Cite Moura et al. 2016 *Nat Genet* (doi:10.1038/ng.3651). |
| Refresh | Locus set is stable. Review quarterly and re-pack when Pasteur / Chewie-NS publish a new allele dump worth pinning. Do not float `latest`. |
| Notes | Ran only for `Listeria monocytogenes` when `--cgmlst_listeria` is set. Skip with an unset param or `--skip_cgmlst`. `build_dbs.py` matches Chewie-NS by species id plus schema name and parses JSON-LD `{type,value}` fields. A bare `/zip` URL returns a small JSON list and is not a schema archive. |

### Salmonella enterica Enterobase-style cgMLST

| | |
|---|---|
| Param | `--cgmlst_salmonella` |
| Default | unset (skipped). Bring your own scheme tar.gz. |
| Scheme key | `enterobase_senterica` |
| Version | `cgmlst_v2` — EnteroBase Salmonella cgMLST v2. Source listing has 3002 loci; PrepExternalSchema keeps **3001 of 3002** (`STMMW_11461` dropped: 0 valid CDS). |
| Source | https://enterobase.warwick.ac.uk/schemes/Salmonella.cgMLSTv2/ converted with `chewie PrepExternalSchema` and `Salmonella_enterica.trn`. Chewie-NS Salmonella enterica has only **wgMLST**; do not pack that. |
| Licence | academic use; commercial use requires licence from provider ([EnteroBase terms of use](https://enterobase.readthedocs.io/en/latest/enterobase-terms-of-use.html)). chewBBACA software is GPL-3.0. |
| Refresh | Enterobase alleles update continuously. Pin a dated conversion; review quarterly. Do not float `latest`. |
| Notes | Ran for `Salmonella enterica` and `Salmonella typhimurium` when `--cgmlst_salmonella` is set. Skip with an unset param or `--skip_cgmlst`. `build_dbs.py` logs loci dropped by PrepExternalSchema. |

## Species map (not a sequence DB)

`assets/species_map.tsv` columns: `species`, `amrfinder_organism`, `mlst_scheme`, `serotyper`, `cgmlst_scheme`.

Used after the Kraken 2 gate to set AMRFinderPlus `--organism`, optional `mlst --scheme`, and which serotyper / cgMLST scheme to run. `amrfinder_organism` must be empty or an exact `--list_organisms` name for AMRFinderPlus 4.2.7 / database 2026-10-29.1; empty means skip `--organism` (acquired-gene search still runs). Serotyper and cgMLST scheme require an exact species match (no genus fallback). Unknown species leave those fields empty.

Phase 2 typing tools:

| Species | serotyper | cgmlst_scheme |
|---|---|---|
| Listeria monocytogenes | lissero | cgMLST1748 |
| Salmonella enterica / typhimurium | sistr,seqsero2 | enterobase_senterica |
| Escherichia coli | ectyper | (none) |
| Klebsiella pneumoniae | kleborate | (none) |

Enterobacter, Campylobacter, and Staphylococcus aureus stay as MLST / AMRFinderPlus-only rows. Species with no scheme pass through typing TSVs as `NA`.
