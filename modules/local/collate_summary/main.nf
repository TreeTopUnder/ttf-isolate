process COLLATE_ISOLATE_SUMMARY {
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ca/ca12480e865de90051752075ee6b31c83559fa37775901622ca685b776912bb0/data'
        : 'community.wave.seqera.io/library/python:3.12.2--37a94ef16a29fce0'}"

    input:
    path species_tsvs, stageAs: "species/*"
    path quast_tsvs  , stageAs: "quast/*"
    path checkm2_tsv
    path mlst_tsvs   , stageAs: "mlst/*"
    path serotype_tsv
    path cgmlst_summary_tsv

    output:
    path "isolate_summary.tsv", emit: tsv
    path "versions.yml"       , emit: versions

    script:
    def checkm2_arg = checkm2_tsv ? "--checkm2 ${checkm2_tsv}" : ""
    """
    collate_isolate_summary.py \\
        --species species/* \\
        --quast quast/* \\
        ${checkm2_arg} \\
        --mlst mlst/* \\
        --serotype ${serotype_tsv} \\
        --cgmlst-summary ${cgmlst_summary_tsv} \\
        --output isolate_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def checkm2_arg = checkm2_tsv ? "--checkm2 ${checkm2_tsv}" : ""
    """
    collate_isolate_summary.py \\
        --species species/* \\
        --quast quast/* \\
        ${checkm2_arg} \\
        --mlst mlst/* \\
        --serotype ${serotype_tsv} \\
        --cgmlst-summary ${cgmlst_summary_tsv} \\
        --output isolate_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
