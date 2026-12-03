include { FASTP } from '../modules/nf-core/fastp/main'
include { SHOVILL } from '../modules/nf-core/shovill/main'
include { QUAST } from '../modules/nf-core/quast/main'
include { CHECKM2_PREDICT as CHECKM2 } from '../modules/nf-core/checkm2/predict/main'
include { KRAKEN2_KRAKEN2 as KRAKEN2 } from '../modules/nf-core/kraken2/kraken2/main'
include { BAKTA_BAKTA as BAKTA } from '../modules/nf-core/bakta/bakta/main'
include { MLST } from '../modules/nf-core/mlst/main'
include { AMRFINDERPLUS_RUN } from '../modules/nf-core/amrfinderplus/run/main'
include { HAMRONIZATION_AMRFINDERPLUS } from '../modules/nf-core/hamronization/amrfinderplus/main'
include { HAMRONIZATION_SUMMARIZE } from '../modules/nf-core/hamronization/summarize/main'
include { LISSERO } from '../modules/nf-core/lissero/main'
include { SISTR } from '../modules/nf-core/sistr/main'
include { SEQSERO2 } from '../modules/nf-core/seqsero2/main'
include { ECTYPER } from '../modules/nf-core/ectyper/main'
include { KLEBORATE } from '../modules/nf-core/kleborate/main'
include { CHEWBBACA_ALLELECALL as CHEWBBACA_LISTERIA } from '../modules/nf-core/chewbbaca/allelecall/main'
include { CHEWBBACA_ALLELECALL as CHEWBBACA_SALMONELLA } from '../modules/nf-core/chewbbaca/allelecall/main'
include { MULTIQC } from '../modules/nf-core/multiqc/main'
include { UNTAR as UNTAR_KRAKEN2 } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_CHECKM2 } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_BAKTA } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_AMRFINDER } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_CGMLST_LISTERIA } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_CGMLST_SALMONELLA } from '../modules/nf-core/untar/main'
include { STAGE_ASSEMBLY } from '../modules/local/stage_assembly/main'
include { INDEX_AMRFINDER } from '../modules/local/index_amrfinder/main'
include { PARSE_KRAKEN2 } from '../modules/local/parse_kraken2/main'
include { COLLATE_TYPING } from '../modules/local/collate_typing/main'
include { COLLATE_ISOLATE_SUMMARY } from '../modules/local/collate_summary/main'
include { AMR_ADD_SAMPLE } from '../modules/local/amr_add_sample/main'
include { DUMP_VERSIONS } from '../modules/local/dump_versions/main'

def applySpeciesRow(meta, tsv) {
    def updated = meta instanceof Map ? new LinkedHashMap(meta) : [id: meta.toString()]
    def lines = tsv.exists() ? tsv.text.readLines() : []
    if (lines.size() >= 2) {
        def headers = lines[0].split('\t', -1)
        def values = lines[1].split('\t', -1)
        def row = [:]
        headers.eachWithIndex { h, i -> row[h] = i < values.size() ? values[i] : '' }
        updated.species = row.species ?: updated.species_user ?: ''
        updated.amrfinder_organism = (row.amrfinder_organism ?: '').toString().trim()
        updated.mlst_scheme = row.mlst_scheme ?: ''
        updated.serotyper = row.serotyper ?: ''
        updated.cgmlst_scheme = row.cgmlst_scheme ?: ''
        updated.species_fraction = row.species_fraction ?: ''
        updated.contamination_flag = row.contamination_flag ?: ''
        updated.species_source = row.species_source ?: ''
    }
    return updated
}

def hasTypingTool(meta, tool) {
    def raw = meta instanceof Map ? (meta.serotyper ?: '') : ''
    return raw.tokenize(',').collect { it.trim().toLowerCase() }.contains(tool.toString().toLowerCase())
}

def findDbFile(dir, suffix) {
    if (!dir) {
        return dir
    }
    def hits = []
    def root = file(dir)
    if (root.isFile() && root.name.endsWith(suffix)) {
        return root
    }
    if (root.exists() && root.isDirectory()) {
        root.eachFileRecurse { f ->
            if (f.isFile() && f.name.endsWith(suffix)) {
                hits << f
            }
        }
    }
    return hits ? hits[0] : root
}

workflow TTF_ISOLATE {
    take:
    ch_input
    ch_kraken2_archive
    ch_checkm2_archive
    ch_bakta_archive
    ch_amrfinder_archive
    ch_species_map
    ch_cgmlst_listeria_archive
    ch_cgmlst_salmonella_archive

    main:
    def skipLissero    = RefPaths.truthyParam(params.skip_lissero)
    def skipSistr      = RefPaths.truthyParam(params.skip_sistr)
    def skipSeqsero2   = RefPaths.truthyParam(params.skip_seqsero2)
    def skipEctyper    = RefPaths.truthyParam(params.skip_ectyper)
    def skipKleborate  = RefPaths.truthyParam(params.skip_kleborate)
    def skipCgmlst     = RefPaths.truthyParam(params.skip_cgmlst)
    def haveListeriaScheme = RefPaths.normalize(params.cgmlst_listeria)
    def haveSalmonellaScheme = RefPaths.normalize(params.cgmlst_salmonella)
    def runListeriaCgmlst = !skipCgmlst && haveListeriaScheme
    def runSalmonellaCgmlst = !skipCgmlst && haveSalmonellaScheme

    if (!skipCgmlst && !haveListeriaScheme) {
        log.warn "cgMLST Listeria scheme (--cgmlst_listeria) is unset; chewBBACA for Listeria is skipped. Bring your own tar.gz (Pasteur BIGSdb terms). Typing TSV cgMLST columns will be NA."
    }
    if (!skipCgmlst && !haveSalmonellaScheme) {
        log.warn "cgMLST Salmonella scheme (--cgmlst_salmonella) is unset; chewBBACA for Salmonella is skipped. Bring your own tar.gz (EnteroBase terms). Typing TSV cgMLST columns will be NA."
    }

    ch_multiqc_files = Channel.empty()
    ch_optional_typing = Channel.fromPath("${projectDir}/assets/empty.keep")

    FASTP(
        ch_input.map { meta, reads -> [meta, reads, []] },
        false,
        false,
        false
    )
    ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.collect { it[1] })

    UNTAR_KRAKEN2(ch_kraken2_archive)
    UNTAR_BAKTA(ch_bakta_archive)
    UNTAR_AMRFINDER(ch_amrfinder_archive)

    def run_checkm2 = !RefPaths.truthyParam(params.skip_checkm2) && RefPaths.normalize(params.checkm2_db)
    ch_checkm2_to_untar = ch_checkm2_archive.filter { _meta, path -> run_checkm2 && path }
    UNTAR_CHECKM2(ch_checkm2_to_untar)

    ch_kraken_db = UNTAR_KRAKEN2.out.untar
        .map { _meta, dir -> dir }
        .collect()
        .map { dirs -> dirs[0] }

    ch_checkm2_db = UNTAR_CHECKM2.out.untar
        .map { meta, dir -> [meta, findDbFile(dir, '.dmnd')] }

    ch_bakta_db = UNTAR_BAKTA.out.untar
        .map { _meta, dir -> dir }
        .collect()
        .map { dirs -> dirs[0] }

    INDEX_AMRFINDER(
        UNTAR_AMRFINDER.out.untar
            .map { _meta, dir -> dir }
            .collect()
            .map { dirs -> dirs[0] }
    )
    ch_amrfinder_db = INDEX_AMRFINDER.out.db
        .collect()
        .map { dirs -> dirs[0] }

    KRAKEN2(
        FASTP.out.reads,
        ch_kraken_db,
        false,
        false
    )
    ch_multiqc_files = ch_multiqc_files.mix(KRAKEN2.out.report.collect { it[1] })

    PARSE_KRAKEN2(
        KRAKEN2.out.report,
        ch_species_map,
        params.min_species_fraction,
        params.max_secondary_fraction
    )

    ch_typed_meta = PARSE_KRAKEN2.out.tsv.map { meta, tsv ->
        def typed = applySpeciesRow(meta, tsv)
        [typed.id, typed]
    }

    SHOVILL(FASTP.out.reads)
    STAGE_ASSEMBLY(SHOVILL.out.contigs)

    ch_typed_assembly = STAGE_ASSEMBLY.out.fasta
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(ch_typed_meta)
        .map { _id, _meta, fasta, typed -> [typed, fasta] }

    QUAST(
        STAGE_ASSEMBLY.out.fasta,
        Channel.value([[:], []]),
        Channel.value([[:], []])
    )
    ch_multiqc_files = ch_multiqc_files.mix(QUAST.out.tsv.collect { it[1] })

    if (run_checkm2) {
        ch_checkm2_input = STAGE_ASSEMBLY.out.fasta
            .map { _meta, fasta -> fasta }
            .collect()
            .map { files -> [[id: 'all_isolates'], files] }
        CHECKM2(ch_checkm2_input, ch_checkm2_db)
        ch_checkm2_tsv = CHECKM2.out.checkm2_tsv
            .map { _meta, tsv -> tsv }
            .collect()
            .map { files -> files[0] }
    } else {
        ch_checkm2_tsv = Channel.value(file("${projectDir}/assets/checkm2_skipped.tsv", checkIfExists: true))
    }

    BAKTA(
        ch_typed_assembly,
        ch_bakta_db,
        [],
        [],
        [],
        []
    )

    MLST(ch_typed_assembly)

    AMRFINDERPLUS_RUN(
        ch_typed_assembly.map { meta, fasta ->
            // nf-core AMRFINDERPLUS_RUN omits --organism when this value is empty.
            [meta, fasta, (meta.amrfinder_organism ?: '').toString().trim(), false]
        },
        ch_amrfinder_db
    )

    HAMRONIZATION_AMRFINDERPLUS(
        AMRFINDERPLUS_RUN.out.report,
        'tsv',
        AMRFINDERPLUS_RUN.out.tool_version,
        AMRFINDERPLUS_RUN.out.db_version
    )

    ch_hamr_reports = HAMRONIZATION_AMRFINDERPLUS.out.tsv
        .map { _meta, tsv -> tsv }
        .collect()

    HAMRONIZATION_SUMMARIZE(ch_hamr_reports, 'tsv')
    AMR_ADD_SAMPLE(HAMRONIZATION_SUMMARIZE.out.tsv)

    LISSERO(
        ch_typed_assembly.filter { meta, _fasta -> !skipLissero && hasTypingTool(meta, 'lissero') }
    )
    SISTR(
        ch_typed_assembly.filter { meta, _fasta -> !skipSistr && hasTypingTool(meta, 'sistr') }
    )
    SEQSERO2(
        ch_typed_assembly.filter { meta, _fasta -> !skipSeqsero2 && hasTypingTool(meta, 'seqsero2') }
    )
    ECTYPER(
        ch_typed_assembly.filter { meta, _fasta -> !skipEctyper && hasTypingTool(meta, 'ectyper') }
    )
    KLEBORATE(
        ch_typed_assembly.filter { meta, _fasta -> !skipKleborate && hasTypingTool(meta, 'kleborate') }
    )

    ch_optional_typing = ch_optional_typing
        .mix(LISSERO.out.tsv.map { _meta, tsv -> tsv })
        .mix(SISTR.out.tsv.map { _meta, tsv -> tsv })
        .mix(SEQSERO2.out.tsv.map { _meta, tsv -> tsv })
        .mix(ECTYPER.out.tsv.map { _meta, tsv -> tsv })
        .mix(KLEBORATE.out.txt.map { _meta, txt -> txt })

    ch_listeria_to_untar = ch_cgmlst_listeria_archive.filter { _meta, path -> runListeriaCgmlst && path }
    ch_salmonella_to_untar = ch_cgmlst_salmonella_archive.filter { _meta, path -> runSalmonellaCgmlst && path }
    UNTAR_CGMLST_LISTERIA(ch_listeria_to_untar)
    UNTAR_CGMLST_SALMONELLA(ch_salmonella_to_untar)

    if (runListeriaCgmlst) {
        CHEWBBACA_LISTERIA(
            ch_typed_assembly
                .filter { meta, _fasta -> (meta.cgmlst_scheme ?: '') == 'cgMLST1748' }
                .map { _meta, fasta -> fasta }
                .collect()
                .filter { files -> files.size() > 0 }
                .map { files -> [[id: 'cgMLST1748'], files] },
            UNTAR_CGMLST_LISTERIA.out.untar
        )
        ch_optional_typing = ch_optional_typing
            .mix(CHEWBBACA_LISTERIA.out.alleles.map { _meta, tsv -> tsv })
            .mix(CHEWBBACA_LISTERIA.out.stats.map { _meta, tsv -> tsv })
    }
    if (runSalmonellaCgmlst) {
        CHEWBBACA_SALMONELLA(
            ch_typed_assembly
                .filter { meta, _fasta -> (meta.cgmlst_scheme ?: '') == 'enterobase_senterica' }
                .map { _meta, fasta -> fasta }
                .collect()
                .filter { files -> files.size() > 0 }
                .map { files -> [[id: 'enterobase_senterica'], files] },
            UNTAR_CGMLST_SALMONELLA.out.untar
        )
        ch_optional_typing = ch_optional_typing
            .mix(CHEWBBACA_SALMONELLA.out.alleles.map { _meta, tsv -> tsv })
            .mix(CHEWBBACA_SALMONELLA.out.stats.map { _meta, tsv -> tsv })
    }

    COLLATE_TYPING(
        PARSE_KRAKEN2.out.tsv.map { _meta, tsv -> tsv }.collect(),
        ch_optional_typing.collect()
    )

    COLLATE_ISOLATE_SUMMARY(
        PARSE_KRAKEN2.out.tsv.map { _meta, tsv -> tsv }.collect(),
        QUAST.out.tsv.map { _meta, tsv -> tsv }.collect(),
        ch_checkm2_tsv,
        MLST.out.tsv.map { _meta, tsv -> tsv }.collect(),
        COLLATE_TYPING.out.serotype,
        COLLATE_TYPING.out.summary
    )

    ch_topic_versions = channel.topic('versions')
        .map { proc, tool, ver -> "${proc}\t${tool}\t${ver}" }
        .unique()
        .collect()

    DUMP_VERSIONS(
        ch_topic_versions,
        workflow.manifest.name,
        workflow.manifest.version,
        workflow.nextflow.version
    )

    ch_multiqc_files = ch_multiqc_files.mix(DUMP_VERSIONS.out.yml)

    MULTIQC(
        ch_multiqc_files
            .collect()
            .map { files ->
                [
                    [id: 'multiqc'],
                    files,
                    file("${projectDir}/assets/multiqc_config.yml"),
                    [],
                    [],
                    []
                ]
            }
    )

    emit:
    summary = COLLATE_ISOLATE_SUMMARY.out.tsv
    amr     = AMR_ADD_SAMPLE.out.tsv
    serotype = COLLATE_TYPING.out.serotype
    cgmlst_alleles = COLLATE_TYPING.out.alleles
    cgmlst_summary = COLLATE_TYPING.out.summary
}
