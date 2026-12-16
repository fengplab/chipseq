/*
 * Convert a feature BigBed supplied by the user (e.g. --censat_bigbed) back to plain BED, so that it is classified
 * by bin/features_to_bed.py (FEATURES_TO_BED) exactly like a BED source. Columns are bigBedToBed's, unchanged.
 */
process BIGBED_TO_SOURCE_BED {
    tag "$meta.id"
    label 'process_single'

    conda "bioconda::ucsc-bigbedtobed=482"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ucsc-bigbedtobed:482--h0b57e2e_0' :
        'biocontainers/ucsc-bigbedtobed:482--h0b57e2e_0' }"

    input:
    tuple val(meta), path(bigbed)

    output:
    tuple val(meta), path("*.from_bigbed.bed"), emit: bed
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def VERSION = '482' // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    """
    set -euo pipefail
    bigBedToBed $bigbed tmp.bed
    if [ ! -s tmp.bed ]; then
        echo "ERROR: $bigbed holds no features" >&2
        exit 1
    fi
    echo "${meta.id}: \$(wc -l < tmp.bed) features read from $bigbed" >&2
    mv tmp.bed ${prefix}.from_bigbed.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ucsc: $VERSION
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'chr1\\t0\\t1\\tstub\\n' > ${prefix}.from_bigbed.bed
    printf '"%s":\\n    ucsc: stub\\n' "${task.process}" > versions.yml
    """
}
