process COLLATE_ISOLATE_SUMMARY {
    label 'process_single'

    input:
    path species_tsvs, stageAs: "species/*"
    path quast_tsvs  , stageAs: "quast/*"
    path checkm2_tsv
    path mlst_tsvs   , stageAs: "mlst/*"

    output:
    path "isolate_summary.tsv", emit: tsv
    path "versions.yml"       , emit: versions

    script:
    """
    collate_isolate_summary.py \\
        --species species/* \\
        --quast quast/* \\
        --checkm2 ${checkm2_tsv} \\
        --mlst mlst/* \\
        --output isolate_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    collate_isolate_summary.py \\
        --species species/* \\
        --quast quast/* \\
        --checkm2 ${checkm2_tsv} \\
        --mlst mlst/* \\
        --output isolate_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
