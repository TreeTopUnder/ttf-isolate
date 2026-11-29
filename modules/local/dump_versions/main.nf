process DUMP_VERSIONS {
    label 'process_single'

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
