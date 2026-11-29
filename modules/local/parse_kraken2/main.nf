process PARSE_KRAKEN2 {
    tag "${meta.id}"
    label 'process_single'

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
