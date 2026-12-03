# ttf-isolate

Bacterial isolate whole-genome sequencing (Illumina paired-end) — a lean Nextflow DSL2 pipeline for TreeTopFlow.

**Research use only. Not for clinical or diagnostic use.**

Version `0.2.3` takes a samplesheet of Illumina PE isolates through fastp, Shovill, QUAST, Kraken 2 (species / contamination gate), Bakta, mlst, AMRFinderPlus, hAMRonization, species-specific serotyping / cgMLST, and MultiQC. CheckM2 is optional and off by default (`--skip_checkm2 true`). chewBBACA cgMLST schemes are bring-your-own (Pasteur BIGSdb / EnteroBase terms; params default to unset). The Kraken 2 archive param is `--kraken2_db_tar` (not `--kraken2_db`). AMRFinderPlus `--organism` is passed only for taxa the pinned 4.2.7 database lists (`amrfinder --list_organisms`); unsupported species such as *Listeria monocytogenes* still get acquired-gene AMR calls.

## Inputs

`--input` samplesheet CSV (required):

```csv
sample,fastq_1,fastq_2,species
ERR022075,/path/to/ERR022075_1.fastq.gz,/path/to/ERR022075_2.fastq.gz,Listeria monocytogenes
SRR1966441,/path/to/SRR1966441_1.fastq.gz,/path/to/SRR1966441_2.fastq.gz,
```

- Illumina paired-end is required (`fastq_1` and `fastq_2`)
- `species` is optional. When empty, Kraken 2 supplies the species used for AMRFinderPlus `--organism` (only when that name is in `assets/amrfinder_organisms.txt`), mlst `--scheme`, serotyping, and cgMLST via `assets/species_map.tsv`. Unsupported AMRFinderPlus organisms omit `--organism`.
- Paths may be absolute or relative to the launch directory / pipeline root
- Public ENA URLs for the documented test isolates: `assets/samplesheet.public.csv` (do not commit reads)

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` | required | Samplesheet CSV |
| `--outdir` | required | Output directory (local or `s3://`) |
| `--amrfinder_db` | `s3://codonyat/refdb/public/amrfinderplus/2026-10-29.1/amrfinderplus-2026-10-29.1.tar.gz` | AMRFinderPlus DB tar.gz |
| `--bakta_db` | `s3://codonyat/refdb/public/bakta/6.0/bakta-light-6.0.tar.gz` | Bakta light DB tar.gz |
| `--bakta_db_full` | unset | Bakta full DB tar.gz. Not published by TreeTopFlow; bring your own if `--bakta_db_type full`. |
| `--bakta_db_type` | `light` | `light` or `full` |
| `--skip_checkm2` | `true` | Skip CheckM2 (default). CheckM2 is optional and not part of the default run. |
| `--checkm2_db` | unset | CheckM2 DB tar.gz. Required when `--skip_checkm2 false`. Not provided by TreeTopFlow; bring your own if you enable it. |
| `--kraken2_db_tar` | `s3://codonyat/refdb/public/kraken2/k2_standard_16_GB_20261022/k2_standard_16_GB_20261022.tar.gz` | Kraken 2 Standard-16 tar.gz. Named `--kraken2_db_tar` so TreeTopFlow does not strip it; the launcher-injected `params.kraken2_db` directory is ignored. |
| `--cgmlst_listeria` | unset | Listeria Pasteur/Moura cgMLST1748 scheme tar.gz. Bring your own (Pasteur BIGSdb terms). |
| `--cgmlst_salmonella` | unset | Salmonella Enterobase-style cgMLST scheme tar.gz. Bring your own (EnteroBase terms). |
| `--species_map` | `assets/species_map.tsv` | species → AMRFinder organism, mlst scheme, serotyper, cgMLST scheme |
| `--skip_lissero` / `--skip_sistr` / `--skip_seqsero2` / `--skip_ectyper` / `--skip_kleborate` / `--skip_cgmlst` | `false` | Skip the named typing module |
| `--min_read_len` | `50` | fastp `--length_required` |
| `--min_species_fraction` | `0.90` | Kraken 2 top-species fraction gate |
| `--max_secondary_fraction` | `0.10` | Kraken 2 secondary-species fraction gate |
| `--db_batch_size` | `20` | Documented CheckM2 batch hint (MVP collects the full cohort into one CheckM2 task) |
| `--large_queue` | `codonyat-queue-large` | AWS Batch queue for BAKTA, CHECKM2, KRAKEN2, UNTAR_KRAKEN2, chewBBACA |
| `--build_dbs` | `false` | Package databases locally instead of running isolates |
| `--build_dbs_outdir` | | Local directory for packaged tar.gz + md5 (not `s3://`) |
| `--build_dbs_only` | | Optional subset passed to `bin/build_dbs.py --only` (alias `--build_dbs_only`): `kraken2,checkm2,bakta_light,bakta_full,amrfinderplus,chewbbaca_cgMLST1748,chewbbaca_enterobase_senterica` |

Database params must be **tar.gz archives**. The pipeline unpacks them. See [docs/databases.md](docs/databases.md) for source URLs, versions, licences, and refresh cadence.

## Outputs

```
outdir/
  results/isolate_summary.tsv
  results/amr.tsv
  results/typing/serotype.tsv
  results/typing/cgmlst_alleles.tsv
  results/typing/cgmlst_summary.tsv
  fastp/*.fastp.json
  fastp/*.fastp.html
  shovill/<sample>/contigs.fa
  quast/<sample>.tsv
  checkm2/all_isolates_checkm2_report.tsv   # only when --skip_checkm2 false
  kraken2/<sample>.kraken2.report.txt
  kraken2/<sample>.species.tsv
  bakta/<sample>/
  mlst/<sample>.tsv
  amrfinderplus/<sample>.tsv
  hamronization/<sample>.tsv
  lissero/<sample>.tsv
  sistr/
  seqsero2/<sample>/
  ectyper/
  kleborate/
  chewbbaca/<scheme>/
  multiqc/multiqc_report.html
  multiqc/multiqc_data/
  pipeline_info/software_versions.yml
```

`results/isolate_summary.tsv` is one tidy row per isolate:

`sample`, `species`, `species_fraction`, `contamination_flag`, `n_contigs`, `total_length`, `n50`, `gc`, `checkm2_completeness`, `checkm2_contamination`, `mlst_scheme`, `st`, `alleles`, `serotype`, `cgmlst_completeness`

`checkm2_completeness` and `checkm2_contamination` are `NA` when CheckM2 is skipped (the default).

`results/amr.tsv` is the hAMRonization combined TSV with a leading `sample` column.

`results/typing/serotype.tsv` is long-format (one row per sample and serotyper). `results/typing/cgmlst_alleles.tsv` is one row per sample × locus. Species with no scheme, skipped modules, and empty tool output are `NA`.

Column types and units: [schemas/isolate_summary.schema.json](schemas/isolate_summary.schema.json), [schemas/amr.schema.json](schemas/amr.schema.json), [schemas/serotype.schema.json](schemas/serotype.schema.json), [schemas/cgmlst_alleles.schema.json](schemas/cgmlst_alleles.schema.json), [schemas/cgmlst_summary.schema.json](schemas/cgmlst_summary.schema.json).

Contamination is flagged when the Kraken 2 top-species fraction is below `--min_species_fraction`, a secondary species exceeds `--max_secondary_fraction`, or a user-supplied species disagrees with Kraken 2.

## Database layout

```
s3://codonyat/refdb/public/<db>/<version>/<file>.tar.gz
```

| DB | Version | Default object |
|---|---|---|
| Kraken 2 Standard-16 | `k2_standard_16_GB_20261022` | `kraken2/k2_standard_16_GB_20261022/k2_standard_16_GB_20261022.tar.gz` |
| Bakta light / full | `6.0` | `bakta/6.0/bakta-light-6.0.tar.gz` / `bakta-full-6.0.tar.gz` |
| AMRFinderPlus | `2026-10-29.1` | `amrfinderplus/2026-10-29.1/amrfinderplus-2026-10-29.1.tar.gz` |
| Listeria cgMLST1748 | `moura2016` | bring your own (`chewbbaca/cgMLST1748/moura2016/` local pack layout) |
| Salmonella cgMLST | `cgmlst_v2` | bring your own (`chewbbaca/enterobase_senterica/cgmlst_v2/` local pack layout) |

CheckM2 is optional and off by default. TreeTopFlow does **not** provide a CheckM2 database; bring your own tar.gz if you enable it with `--skip_checkm2 false --checkm2_db <path>`.

Pack locally (does **not** write to S3). `bin/build_dbs.py` uses `--only`; `--build_dbs_only` is an alias (and the Nextflow param):

```bash
bin/build_dbs.py --outdir ./refdb --dry-run
bin/build_dbs.py --outdir ./refdb --only bakta_light
nextflow run . --build_dbs --build_dbs_outdir ./refdb --build_dbs_only bakta_light
```

## Run

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  -profile docker
```

AWS Batch (TreeTopFlow controllers pass the worker config with `-c`; do not require `--aws_queue`):

```bash
nextflow run . \
  -profile awsbatch \
  -c /path/to/worker/awsbatch.config \
  -work-dir s3://bucket/work \
  --input samplesheet.csv \
  --outdir s3://bucket/results
```

`BAKTA`, `CHECKM2` (when enabled), `KRAKEN2`, `UNTAR_KRAKEN2`, and chewBBACA AlleleCall are routed to `--large_queue` (default `codonyat-queue-large`) via `withName` in the awsbatch profile. `UNTAR_KRAKEN2` is sized for the ~12 GB Standard-16 archive (16 GB RAM, 80 GB disk). Everything else uses the default queue from the worker `-c` file.

Serotyping runs only for the matching species (LisSero, SISTR, SeqSero2, ECTyper, Kleborate). cgMLST runs for Listeria and Salmonella. Other mapped species stay MLST/AMRFinderPlus-only and pass through typing tables as `NA`.

Optional CLI overrides (`--aws_queue`, `--aws_region`, `--aws_cli_path`) apply only when set.

Stub-run (DAG compile, no containers, tiny fixture DBs). Default skips CheckM2:

```bash
nextflow run . -profile test -stub-run --outdir results_stub
nextflow run . -profile test -stub-run --skip_checkm2 false --outdir results_stub_checkm2
```

Helper-script tests and nf-test:

```bash
python tests/test_scripts.py
nf-test test tests/pipeline.nf.test --profile test
```

## Modules

Standard `nf-core/modules` (see `modules.json`):

- `nf-core/fastp`
- `nf-core/shovill`
- `nf-core/quast`
- `nf-core/checkm2/predict` (aliased `CHECKM2`; optional, skipped by default; all isolates collected into one task when enabled)
- `nf-core/kraken2/kraken2` (aliased `KRAKEN2`; `--memory-mapping`)
- `nf-core/bakta/bakta` (aliased `BAKTA`)
- `nf-core/mlst`
- `nf-core/amrfinderplus/run`
- `nf-core/hamronization/amrfinderplus`
- `nf-core/hamronization/summarize`
- `nf-core/multiqc`
- `nf-core/untar`
- `nf-core/lissero`
- `nf-core/sistr`
- `nf-core/seqsero2` (assemblies: `-m k -t 4`)
- `nf-core/ectyper`
- `nf-core/kleborate`
- `nf-core/chewbbaca/allelecall`

Local helpers: `STAGE_ASSEMBLY`, `PARSE_KRAKEN2`, `INDEX_AMRFINDER`, `COLLATE_TYPING`, `COLLATE_ISOLATE_SUMMARY`, `AMR_ADD_SAMPLE`, `DUMP_VERSIONS`, `BUILD_DBS`.

Kraken 2 and Bakta stay per-sample because the nf-core CLIs take one isolate. When CheckM2 is enabled it natively accepts multiple FASTA files; those are collected so the Diamond DB is staged once per run.

## License

MIT. nf-core modules retain their upstream MIT license. fastp, Shovill, QUAST, CheckM2, Kraken 2, Bakta, mlst, AMRFinderPlus, hAMRonization, LisSero, SISTR, SeqSero2, ECTyper, Kleborate, chewBBACA, and MultiQC retain their respective licenses (Bakta software is GPL-3.0). Database licences — including Bakta DB 6.0 CC-BY 4.0 — are listed in [docs/databases.md](docs/databases.md).
