process INDEX_AMRFINDER {
    label 'process_medium'

    conda "${projectDir}/modules/nf-core/amrfinderplus/run/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/00/00cad0bb4c7cb85b0906f357e5197bcabb32569f9b48ff049f081b5bafd04aca/data'
        : 'community.wave.seqera.io/library/ncbi-amrfinderplus:4.2.7--01f7d2a8fad0d3aa'}"

    input:
    path db

    output:
    path "amrfinder_db_indexed", emit: db
    path "versions.yml"        , emit: versions

    script:
    """
    mkdir -p amrfinder_db_indexed
    cp -a -- ${db}/. amrfinder_db_indexed/

    if ! { ls amrfinder_db_indexed/AMRProt*.p* && ls amrfinder_db_indexed/AMR_DNA-*.n* && ls amrfinder_db_indexed/AMR.LIB.h3*; } >/dev/null 2>&1; then
        echo "AMRFinderPlus DB has no BLAST/HMM indexes; running amrfinder_index"
        amrfinder_index amrfinder_db_indexed
    else
        echo "AMRFinderPlus BLAST/HMM indexes already present"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        amrfinderplus: \$(amrfinder --version 2>&1 | head -n1 || echo "unknown")
    END_VERSIONS
    """

    stub:
    """
    mkdir -p amrfinder_db_indexed
    cp -a -- ${db}/. amrfinder_db_indexed/ || true

    if ! { ls amrfinder_db_indexed/AMRProt*.p* && ls amrfinder_db_indexed/AMR_DNA-*.n* && ls amrfinder_db_indexed/AMR.LIB.h3*; } >/dev/null 2>&1; then
        if command -v amrfinder_index >/dev/null 2>&1; then
            amrfinder_index amrfinder_db_indexed
        else
            touch amrfinder_db_indexed/AMRProt.phr
            touch amrfinder_db_indexed/AMR_DNA-Escherichia.nin
            touch amrfinder_db_indexed/AMR.LIB.h3m
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        amrfinderplus: 4.2.7
    END_VERSIONS
    """
}
