process PARSE_KRAKEN2 {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ca/ca12480e865de90051752075ee6b31c83559fa37775901622ca685b776912bb0/data'
        : 'community.wave.seqera.io/library/python:3.12.2--37a94ef16a29fce0'}"

    input:
    tuple val(meta), path(report)
    path species_map
    val min_species_fraction
    val max_secondary_fraction

    output:
    tuple val(meta), path("${meta.id}.species.tsv"), emit: tsv
    path "versions.yml"                           , emit: versions

    script:
    def user_species = meta.species_user ?: ''
    """
    parse_kraken2_report.py \\
        --report ${report} \\
        --sample ${meta.id} \\
        --user-species "${user_species}" \\
        --species-map ${species_map} \\
        --min-species-fraction ${min_species_fraction} \\
        --max-secondary-fraction ${max_secondary_fraction} \\
        --output ${meta.id}.species.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def user_species = meta.species_user ?: ''
    """
    parse_kraken2_report.py \\
        --report ${report} \\
        --sample ${meta.id} \\
        --user-species "${user_species}" \\
        --species-map ${species_map} \\
        --min-species-fraction ${min_species_fraction} \\
        --max-secondary-fraction ${max_secondary_fraction} \\
        --output ${meta.id}.species.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
