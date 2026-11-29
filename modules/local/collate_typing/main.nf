process COLLATE_TYPING {
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ca/ca12480e865de90051752075ee6b31c83559fa37775901622ca685b776912bb0/data'
        : 'community.wave.seqera.io/library/python:3.12.2--37a94ef16a29fce0'}"

    input:
    path species_tsvs  , stageAs: "species/*"
    path optional_files, stageAs: "optional/*"

    output:
    path "serotype.tsv"        , emit: serotype
    path "cgmlst_alleles.tsv"  , emit: alleles
    path "cgmlst_summary.tsv"  , emit: summary
    path "versions.yml"        , emit: versions

    script:
    """
    mkdir -p species optional
    collate_typing.py \\
        --species species/* \\
        --optional optional/* \\
        --serotype-output serotype.tsv \\
        --alleles-output cgmlst_alleles.tsv \\
        --cgmlst-summary-output cgmlst_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p species optional
    collate_typing.py \\
        --species species/* \\
        --optional optional/* \\
        --serotype-output serotype.tsv \\
        --alleles-output cgmlst_alleles.tsv \\
        --cgmlst-summary-output cgmlst_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
