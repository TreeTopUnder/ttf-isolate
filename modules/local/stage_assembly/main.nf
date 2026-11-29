process STAGE_ASSEMBLY {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"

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
