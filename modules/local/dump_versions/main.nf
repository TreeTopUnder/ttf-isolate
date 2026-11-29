process DUMP_VERSIONS {
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ca/ca12480e865de90051752075ee6b31c83559fa37775901622ca685b776912bb0/data'
        : 'community.wave.seqera.io/library/python:3.12.2--37a94ef16a29fce0'}"

    input:
    val topic_rows
    val workflow_name
    val workflow_version
    val nextflow_version

    output:
    path "software_versions.yml", emit: yml

    script:
    def body = (topic_rows instanceof Collection ? topic_rows.join('\n') : (topic_rows ?: ''))
    """
    cat > topic_versions.tsv <<'END_TOPIC'
${body}
END_TOPIC
    dump_versions.py \\
        --topic topic_versions.tsv \\
        --workflow-name ${workflow_name} \\
        --workflow-version ${workflow_version} \\
        --nextflow-version ${nextflow_version} \\
        --output software_versions.yml
    """

    stub:
    def body = (topic_rows instanceof Collection ? topic_rows.join('\n') : (topic_rows ?: ''))
    """
    cat > topic_versions.tsv <<'END_TOPIC'
${body}
END_TOPIC
    dump_versions.py \\
        --topic topic_versions.tsv \\
        --workflow-name ${workflow_name} \\
        --workflow-version ${workflow_version} \\
        --nextflow-version ${nextflow_version} \\
        --output software_versions.yml
    """
}
