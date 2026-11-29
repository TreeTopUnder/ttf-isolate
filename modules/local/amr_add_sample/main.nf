process AMR_ADD_SAMPLE {
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ca/ca12480e865de90051752075ee6b31c83559fa37775901622ca685b776912bb0/data'
        : 'community.wave.seqera.io/library/python:3.12.2--37a94ef16a29fce0'}"

    input:
    path hamronization_tsv

    output:
    path "amr.tsv"     , emit: tsv
    path "versions.yml", emit: versions

    script:
    """
    add_sample_to_amr.py \\
        --input ${hamronization_tsv} \\
        --output amr.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    add_sample_to_amr.py \\
        --input ${hamronization_tsv} \\
        --output amr.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
