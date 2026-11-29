process STAGE_ASSEMBLY {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(contigs)

    output:
    tuple val(meta), path("${meta.id}.fa"), emit: fasta
    path "versions.yml"                  , emit: versions

    script:
    """
    cp ${contigs} ${meta.id}.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        stage_assembly: "1.0.0"
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.fa
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        stage_assembly: "1.0.0"
    END_VERSIONS
    """
}
