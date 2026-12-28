/*
 * Alignment screen: alignment rate, standard error and decision (PASS / RESAMPLE / FAIL) for one subsample.
 * See bin/screen_run_stats.py.
 */
process SCREEN_RUN_STATS {
    tag "${meta.id} attempt ${meta.attempt}"
    label 'process_single'

    conda "conda-forge::python=3.8.3"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.8.3' :
        'biocontainers/python:3.8.3' }"

    input:
    tuple val(meta), path(subsample), path(bowtie2_log), path(contig_counts)
    path viral      // viral_contigs.tsv ([] without --viral_fasta)
    path excluded   // excluded_contigs.txt ([] if none)
    val requested
    val threshold
    val z

    output:
    tuple val(meta), path("*.screen_stats.tsv"), emit: stats
    path "versions.yml"                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.a${meta.attempt}"
    """
    screen_run_stats.py \\
        --run-id ${meta.id} \\
        --library ${meta.library} \\
        ${meta.antibody ? "--antibody ${meta.antibody}" : ''} \\
        ${meta.control ? "--control ${meta.control}" : ''} \\
        ${meta.single_end ? '--single-end' : ''} \\
        --attempt ${meta.attempt} \\
        --seed ${meta.seed} \\
        --requested ${requested} \\
        --subsample ${subsample} \\
        --bowtie2-log ${bowtie2_log} \\
        --contig-counts ${contig_counts} \\
        ${viral ? "--viral ${viral}" : ''} \\
        ${excluded ? "--excluded ${excluded}" : ''} \\
        --threshold ${threshold} \\
        --z ${z} \\
        --out ${prefix}.screen_stats.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.a${meta.attempt}"
    def type   = meta.antibody ? 'IP' : 'input'
    def layout = meta.single_end ? 'single' : 'paired'
    // stub: RESAMPLE on the first subsample and FAIL on the second, so a stub run goes through every branch
    def decision = meta.attempt == 1 ? 'RESAMPLE' : 'FAIL'
    """
    printf 'run_id\\tlibrary\\ttype\\tantibody\\tcontrol\\tlayout\\tattempt\\tseed\\trequested_fragments\\ttotal_fragments\\tsampled_fragments\\tfragments_after_trim\\taligned_fragments\\tpct_aligned\\tse_pct\\tpct_host\\tpct_viral\\tpct_excluded_contigs\\tthreshold_pct\\tz\\tdecision\\n' > ${prefix}.screen_stats.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t1000\\t100\\t100\\t59\\t59.0000\\t4.9183\\t59.0000\\t0.0000\\t0.0000\\t%s\\t%s\\t%s\\n' \\
        "${meta.id}" "${meta.library}" "${type}" "${meta.antibody ?: 'NA'}" "${meta.control ?: 'NA'}" "${layout}" "${meta.attempt}" "${meta.seed}" "${requested}" "${threshold}" "${z}" "${decision}" >> ${prefix}.screen_stats.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
