/*
 * Allo QC, step 2: label each fragment midpoint with the CenSat feature(s) it falls in (bedtools intersect -loj;
 * midpoints outside CenSat keep one line with '.' features). The runs of a library are concatenated in file-name
 * order; bedtools intersect with an unsorted -a writes its output in -a order, which step 3 relies on and checks.
 * Coordinates: both inputs are BED (0-based half-open); midpoints are 1-bp intervals [m, m + 1).
 */
process ALLO_QC_LABEL {
    tag "$meta.id"
    label 'process_single'

    conda "bioconda::bedtools=2.30.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bedtools:2.30.0--hc088bd4_0':
        'biocontainers/bedtools:2.30.0--hc088bd4_0' }"

    input:
    tuple val(meta), path(candidates, stageAs: 'candidates/*'), path(allo, stageAs: 'allo/*')
    path  censat   // BED8 from BIGBED_TO_BED: chrom start end name score strand class family

    output:
    tuple val(meta), path("*.candidates.labelled.bed.gz"), path("*.allo.labelled.bed.gz"), emit: bed
    path "versions.yml"                                                                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -euo pipefail
    awk -F'\\t' 'NF < 7 { print "ERROR: $censat line " NR " has " NF " columns; the CenSat class is read from column 7" > "/dev/stderr"; exit 1 }' $censat

    cat candidates/*.frags.bed.gz | gzip -dc | bedtools intersect -a stdin -b $censat -loj | gzip -c > ${prefix}.candidates.labelled.bed.gz.tmp
    cat allo/*.frags.bed.gz       | gzip -dc | bedtools intersect -a stdin -b $censat -loj | gzip -c > ${prefix}.allo.labelled.bed.gz.tmp
    mv ${prefix}.candidates.labelled.bed.gz.tmp ${prefix}.candidates.labelled.bed.gz
    mv ${prefix}.allo.labelled.bed.gz.tmp ${prefix}.allo.labelled.bed.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed -e "s/bedtools v//g")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -n | gzip -c > ${prefix}.candidates.labelled.bed.gz
    echo -n | gzip -c > ${prefix}.allo.labelled.bed.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: 2.30.0
    END_VERSIONS
    """
}
