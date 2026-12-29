/*
 * Alignment screen: run table and library table (pass/fail, re-sampling, pooled rates, IP-input flags).
 * See bin/screen_summary.py.
 */
process SCREEN_SUMMARY {
    label 'process_single'

    conda "conda-forge::python=3.8.3"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.8.3' :
        'biocontainers/python:3.8.3' }"

    input:
    path stats, stageAs: 'stats/*'
    val threshold

    output:
    path "screen_runs.tsv"     , emit: runs
    path "screen_libraries.tsv", emit: libraries
    path "versions.yml"        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    screen_summary.py stats/* \\
        --threshold ${threshold} \\
        ${args} \\
        --out-runs screen_runs.tsv \\
        --out-libraries screen_libraries.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf 'library\\trun_id\\tstatus\\n' > screen_runs.tsv
    printf 'library\\tstatus\\n' > screen_libraries.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
