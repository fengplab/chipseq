/*
 * Alignment screen, BLAST option: organisms of the best hits of one run's queried reads. See bin/screen_blast_summary.py.
 */
process SCREEN_BLAST_SUMMARY {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.8.3"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.8.3' :
        'biocontainers/python:3.8.3' }"

    input:
    tuple val(meta), path(queries), path(blast)

    output:
    tuple val(meta), path("*.blast_organisms.tsv"), emit: tsv
    path "versions.yml"                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    screen_blast_summary.py \\
        --run-id ${meta.id} \\
        --library ${meta.library} \\
        --queries ${queries} \\
        --blast ${blast} \\
        --out ${prefix}.blast_organisms.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'library\\trun_id\\treads_queried\\treads_with_hit\\trank\\torganism\\tsuperkingdom\\treads\\tpct_of_queried\\n' > ${prefix}.blast_organisms.tsv
    printf '%s\\t%s\\t1\\t1\\t1\\tHomo sapiens\\tEukaryota\\t1\\t100.00\\n' "${meta.library}" "${meta.id}" >> ${prefix}.blast_organisms.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
