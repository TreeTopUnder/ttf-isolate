process COLLATE_TYPING {
    label 'process_single'

    input:
    path species_tsvs  , stageAs: "species/*"
    path optional_files, stageAs: "optional/*"

    output:
    path "serotype.tsv"        , emit: serotype
    path "cgmlst_alleles.tsv"  , emit: alleles
    path "cgmlst_summary.tsv"  , emit: summary
    path "versions.yml"        , emit: versions

    script:
    """
    mkdir -p species optional
    collate_typing.py \\
        --species species/* \\
        --optional optional/* \\
        --serotype-output serotype.tsv \\
        --alleles-output cgmlst_alleles.tsv \\
        --cgmlst-summary-output cgmlst_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p species optional
    collate_typing.py \\
        --species species/* \\
        --optional optional/* \\
        --serotype-output serotype.tsv \\
        --alleles-output cgmlst_alleles.tsv \\
        --cgmlst-summary-output cgmlst_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
