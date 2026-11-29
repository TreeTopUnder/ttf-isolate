process BUILD_DBS {
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ca/ca12480e865de90051752075ee6b31c83559fa37775901622ca685b776912bb0/data'
        : 'community.wave.seqera.io/library/python:3.12.2--37a94ef16a29fce0'}"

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
