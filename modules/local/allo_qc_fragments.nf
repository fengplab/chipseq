/*
 * Allo QC, step 1: fragment midpoints of every candidate read pair (Bowtie2 -k output grouped by read name, as Allo
 * reads it) or of Allo's chosen pairs, one sequencing run at a time. See bin/allo_qc_fragments.py.
 *   mode 'candidates' -> <id>.candidates.frags.bed.gz + <id>.candidates.frag_counts.tsv
 *   mode 'allo'       -> <id>.allo.frags.bed.gz       + <id>.allo.frag_counts.tsv
 * Runs in the deepTools 3.5.5 image only because it already ships python3 + pysam + numpy (reused on purpose until
 * the pipeline gets its own Python image).
 */
process ALLO_QC_FRAGMENTS {
    tag "${meta.id}:${mode}"
    label 'process_single'

    conda "bioconda::deeptools=3.5.5"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/deeptools:3.5.5--pyhdfd78af_0':
        'biocontainers/deeptools:3.5.5--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(bam)
    val   mode   // 'candidates' | 'allo'

    output:
    tuple val(meta), path("*.frags.bed.gz")   , emit: bed
    tuple val(meta), path("*.frag_counts.tsv"), emit: counts
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}.${mode}"
    """
    set -euo pipefail
    allo_qc_fragments.py \\
        --mode $mode \\
        --bam $bam \\
        --run-id ${meta.id} \\
        --out ${prefix}.frags.bed.gz \\
        --counts ${prefix}.frag_counts.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        pysam: \$(python3 -c 'import pysam; print(pysam.__version__)')
    END_VERSIONS
    """

    stub:
    def prefix = "${meta.id}.${mode}"
    """
    echo -n | gzip -c > ${prefix}.frags.bed.gz
    printf 'run\\tmode\\tmetric\\tvalue\\n' > ${prefix}.frag_counts.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.12
        pysam: 0.22
    END_VERSIONS
    """
}
