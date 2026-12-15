/*
 * Allo QC, step 3: CenSat class percentages per library under unique-only / upper-bound / uniform random (n seeded
 * replicates, exact expectation and percentile interval) / first-listed / Allo placement, for each alignment-score
 * tolerance; score-gap distribution of the candidates. See bin/allo_qc_tally.py.
 * Runs in the deepTools 3.5.5 image only because it already ships python3 + numpy (see ALLO_QC_FRAGMENTS).
 */
process ALLO_QC_TALLY {
    tag "$meta.id"
    label 'process_single'

    conda "bioconda::deeptools=3.5.5"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/deeptools:3.5.5--pyhdfd78af_0':
        'biocontainers/deeptools:3.5.5--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(candidates), path(allo), path(counts, stageAs: 'counts/*')

    output:
    tuple val(meta), path("*.allo_qc.censat.tsv")    , emit: censat
    tuple val(meta), path("*.allo_qc.score_gaps.tsv"), emit: gaps
    tuple val(meta), path("*.allo_qc.summary.tsv")   , emit: summary
    tuple val(meta), path("*.allo_qc_mqc.tsv")       , emit: mqc
    path "versions.yml"                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -euo pipefail
    allo_qc_tally.py \\
        --sample ${meta.id} \\
        --candidates $candidates \\
        --allo $allo \\
        --counts counts/* \\
        --prefix $prefix \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        numpy: \$(python3 -c 'import numpy; print(numpy.__version__)')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.allo_qc.censat.tsv ${prefix}.allo_qc.score_gaps.tsv ${prefix}.allo_qc.summary.tsv
    printf '${meta.id}\\t0\\t0\\t0\\t0\\t0\\t0\\t0\\t0\\n' > ${prefix}.allo_qc_mqc.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.12
        numpy: 1.26
    END_VERSIONS
    """
}
