#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { TTF_ISOLATE } from './workflows/isolate'
include { TTF_BUILD_DBS } from './workflows/build_dbs'

def helpMessage() {
    log.info(
        """
        ttf-isolate ${workflow.manifest.version}
        Bacterial isolate whole-genome sequencing (Illumina paired-end) for TreeTopFlow

        Research use only. Not for clinical or diagnostic use.

        Required:
          --input             Samplesheet CSV with columns sample,fastq_1,fastq_2,species
          --outdir            Output directory

        Databases (versioned tar.gz; unpacked by the pipeline):
          --amrfinder_db      AMRFinderPlus DB tar.gz
          --bakta_db          Bakta light DB tar.gz (default)
          --bakta_db_full     Bakta full DB tar.gz (unset by default; bring your own if --bakta_db_type full)
          --bakta_db_type     light | full (default: light)
          --kraken2_db_tar    Kraken2 Standard-16 tar.gz (not --kraken2_db; launcher injects that name)
          --skip_checkm2      Skip CheckM2 (default: true). CheckM2 is optional.
          --checkm2_db        CheckM2 DB tar.gz (required when --skip_checkm2 false; bring your own)
          --cgmlst_listeria   Listeria cgMLST1748 scheme tar.gz (unset by default; bring your own, Pasteur BIGSdb terms)
          --cgmlst_salmonella Salmonella Enterobase-style cgMLST scheme tar.gz (unset by default; bring your own, EnteroBase terms)

        Species / contamination:
          --species_map       TSV mapping species -> amrfinder organism, mlst scheme, serotyper, cgMLST scheme
          --min_species_fraction     Kraken2 top-species fraction gate (default: 0.90)
          --max_secondary_fraction   Secondary species fraction gate (default: 0.10)

        Skip flags:
          --skip_lissero --skip_sistr --skip_seqsero2 --skip_ectyper --skip_kleborate --skip_cgmlst

        Optional:
          --build_dbs         Run the DB packaging helper instead of the isolate workflow
          --build_dbs_outdir  Local directory for packaged tar.gz + md5 sidecars
          --build_dbs_only    Comma-separated subset passed to bin/build_dbs.py --only (alias --build_dbs_only)
        """.stripIndent()
    )
}

def asRefFile(path) {
    def value = RefPaths.normalize(path)
    if (!value) {
        return null
    }
    return file(value)
}

def resolveInputPath(raw) {
    if (raw == null) {
        return null
    }
    def value = raw.toString().trim()
    if (!value) {
        return null
    }
    def candidate = file(value)
    if (candidate.exists()) {
        return candidate
    }
    def fromProject = file("${workflow.projectDir}/${value}")
    if (fromProject.exists()) {
        return fromProject
    }
    return candidate
}

def createFastqChannel(LinkedHashMap row) {
    def meta = [:]
    meta.id = row.sample?.toString()?.trim()
    if (!meta.id) {
        error "Samplesheet rows must include a non-empty 'sample' value"
    }

    def fastq_1 = resolveInputPath(row.fastq_1)
    if (!fastq_1) {
        error "Sample ${meta.id} is missing fastq_1"
    }
    def fastq_2 = resolveInputPath(row.containsKey('fastq_2') ? row.fastq_2 : null)
    if (!fastq_2) {
        error "Sample ${meta.id} is missing fastq_2 (Illumina paired-end is required)"
    }
    meta.single_end = false
    meta.species_user = row.containsKey('species') ? row.species?.toString()?.trim() : ''
    if (!meta.species_user) {
        meta.species_user = ''
    }
    return [meta, [fastq_1, fastq_2]]
}

workflow {
    workflow.onComplete = {
        log.info(workflow.success ? "ttf-isolate completed successfully (research use only)" : "ttf-isolate failed")
    }

    if (params.help) {
        helpMessage()
    }
    else if (params.build_dbs) {
        if (!params.build_dbs_outdir) {
            error "Missing required parameter --build_dbs_outdir (local path; will not write to S3)"
        }
        if (params.build_dbs_outdir.toString().startsWith('s3://')) {
            error "--build_dbs_outdir must be a local path. This helper does not upload to S3."
        }
        TTF_BUILD_DBS()
    }
    else {
        if (!params.input) {
            error "Missing required parameter --input (samplesheet CSV)"
        }
        if (!params.outdir) {
            error "Missing required parameter --outdir"
        }
        if (!(params.bakta_db_type in ['light', 'full'])) {
            error "Parameter --bakta_db_type must be one of: light, full"
        }
        def legacyKraken2Db = params.find { it.key.toString() == 'kraken2_db' }?.value
        if (legacyKraken2Db && !params.kraken2_db_tar) {
            log.warn "Ignoring params.kraken2_db (TreeTopFlow launcher injects an old directory under that name). Set --kraken2_db_tar to a Kraken 2 Standard-16 tar.gz."
        }
        ['amrfinder_db', 'kraken2_db_tar'].each { key ->
            if (!params.get(key)) {
                error "Missing required parameter --${key}"
            }
        }
        def bakta_db_path = params.bakta_db_type == 'full' ? params.bakta_db_full : params.bakta_db
        if (params.bakta_db_type == 'full' && !RefPaths.normalize(params.bakta_db_full)) {
            error "Bakta full DB is selected (--bakta_db_type full) but --bakta_db_full is not set. The full Bakta DB is not provided by TreeTopFlow; bring your own."
        }
        if (!bakta_db_path) {
            error "Missing Bakta database for --bakta_db_type ${params.bakta_db_type}"
        }

        def skip_checkm2 = RefPaths.truthyParam(params.skip_checkm2)
        def checkm2_db_file = skip_checkm2 ? null : asRefFile(params.checkm2_db)
        def run_checkm2 = !skip_checkm2 && checkm2_db_file
        if (!skip_checkm2 && !checkm2_db_file) {
            error "CheckM2 is enabled (--skip_checkm2 false) but --checkm2_db is not set"
        }

        ch_input = Channel
            .fromPath(params.input, checkIfExists: true)
            .splitCsv(header: true)
            .map { row -> createFastqChannel(row) }

        ch_species_map = Channel.value(file(params.species_map, checkIfExists: true))

        ch_checkm2_archive = run_checkm2
            ? Channel.of([[id: 'checkm2_db'], checkm2_db_file])
            : Channel.empty()

        def skip_cgmlst = RefPaths.truthyParam(params.skip_cgmlst)
        def cgmlst_listeria_file = skip_cgmlst ? null : asRefFile(params.cgmlst_listeria)
        def cgmlst_salmonella_file = skip_cgmlst ? null : asRefFile(params.cgmlst_salmonella)

        TTF_ISOLATE(
            ch_input,
            Channel.of([[id: 'kraken2_db'], asRefFile(params.kraken2_db_tar)]),
            ch_checkm2_archive,
            Channel.of([[id: 'bakta_db'], asRefFile(bakta_db_path)]),
            Channel.of([[id: 'amrfinder_db'], asRefFile(params.amrfinder_db)]),
            ch_species_map,
            cgmlst_listeria_file ? Channel.of([[id: 'cgMLST1748'], cgmlst_listeria_file]) : Channel.empty(),
            cgmlst_salmonella_file ? Channel.of([[id: 'enterobase_senterica'], cgmlst_salmonella_file]) : Channel.empty()
        )
    }
}
