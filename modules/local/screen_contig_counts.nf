/*
 * Alignment screen: aligned fragments per contig, counted on primary alignments only (-F 0x904: not unmapped,
 * secondary or supplementary). Paired-end: first mates of proper pairs (-f 0x42), i.e. one count per concordant pair,
 * matching Bowtie2's 'aligned concordantly' totals. Output: contig<TAB>fragments (empty if nothing aligned).
 */
process SCREEN_CONTIG_COUNTS {
    tag "${meta.id} attempt ${meta.attempt}"
    label 'process_single'

    conda "bioconda::samtools=1.20"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.20--h50ea8bc_0' :
        'biocontainers/samtools:1.20--h50ea8bc_0' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("*.contig_counts.tsv"), emit: counts
    path "versions.yml"                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.a${meta.attempt}"
    def pairs  = meta.single_end ? '' : '-f 0x42'
    """
    set -euo pipefail
    samtools view -F 0x904 ${pairs} ${bam} \\
        | cut -f 3 \\
        | LC_ALL=C sort \\
        | uniq -c \\
        | awk 'BEGIN { OFS = "\\t" } { print \$2, \$1 }' > ${prefix}.contig_counts.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | sed -n '1s/^samtools //p')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.a${meta.attempt}"
    """
    printf 'chr1\\t60\\n' > ${prefix}.contig_counts.tsv
    printf '"%s":\\n    samtools: stub\\n' "${task.process}" > versions.yml
    """
}
