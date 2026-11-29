process BUILD_DBS {
    label 'process_single'

    input:
    val only_dbs
    path outdir_marker

    output:
    path "build_dbs.ok", emit: ok

    script:
    def only_arg = only_dbs ? "--only ${only_dbs}" : ""
    """
    mkdir -p "${params.build_dbs_outdir}"
    build_dbs.py --outdir "${params.build_dbs_outdir}" ${only_arg}
    echo "ok" > build_dbs.ok
    """

    stub:
    def only_arg = only_dbs ? "--only ${only_dbs}" : ""
    """
    mkdir -p "${params.build_dbs_outdir}"
    build_dbs.py --outdir "${params.build_dbs_outdir}" ${only_arg} --dry-run
    echo "ok" > build_dbs.ok
    """
}
