process COLLATE_ISOLATE_SUMMARY {
    label 'process_single'

    input:
    path species_tsvs, stageAs: "species/*"
    path quast_tsvs  , stageAs: "quast/*"
    path checkm2_tsv
    path mlst_tsvs   , stageAs: "mlst/*"
    path serotype_tsv
    path cgmlst_summary_tsv

    output:
    path "isolate_summary.tsv", emit: tsv
    path "versions.yml"       , emit: versions

    script:
    def checkm2_arg = checkm2_tsv ? "--checkm2 ${checkm2_tsv}" : ""
    """
    collate_isolate_summary.py \\
        --species species/* \\
        --quast quast/* \\
        ${checkm2_arg} \\
        --mlst mlst/* \\
        --serotype ${serotype_tsv} \\
        --cgmlst-summary ${cgmlst_summary_tsv} \\
        --output isolate_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def checkm2_arg = checkm2_tsv ? "--checkm2 ${checkm2_tsv}" : ""
    """
    collate_isolate_summary.py \\
        --species species/* \\
        --quast quast/* \\
        ${checkm2_arg} \\
        --mlst mlst/* \\
        --serotype ${serotype_tsv} \\
        --cgmlst-summary ${cgmlst_summary_tsv} \\
        --output isolate_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
