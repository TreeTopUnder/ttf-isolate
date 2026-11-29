process AMR_ADD_SAMPLE {
    label 'process_single'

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
