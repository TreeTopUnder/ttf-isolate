include { BUILD_DBS } from '../modules/local/build_dbs/main'

workflow TTF_BUILD_DBS {
    main:
    def only = params.build_dbs_only ?: ''
    BUILD_DBS(only, Channel.value(file("${projectDir}/assets/species_map.tsv")))
}
