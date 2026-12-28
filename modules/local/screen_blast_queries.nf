/*
 * Alignment screen, BLAST option: a random sample of the reads Bowtie2 left unaligned in a failing run's subsample
 * (read 1 of each unaligned pair, or the read for single-end runs), as FASTA for blastn.
 */
process SCREEN_BLAST_QUERIES {
    tag "${meta.id}"
    label 'process_single'

    conda "bioconda::seqtk=1.4"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2d/2dae00435c9dff9202076069bf0d252db26a3e8c708741f17b5fbd053886ff9a/data' :
        'community.wave.seqera.io/library/seqtk:1.4--3fa479d3961a5b8d' }"

    input:
    tuple val(meta), path(unaligned)
    val n_reads
    val seed

    output:
    tuple val(meta), path("*.queries.fa"), emit: fasta
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def r1     = unaligned instanceof List ? unaligned[0] : unaligned
    """
    set -euo pipefail
    gzip -dc ${r1} | seqtk sample -s ${seed} - ${n_reads} | seqtk seq -A - > ${prefix}.queries.fa
    n=\$(awk '/^>/ { c++ } END { print c + 0 }' ${prefix}.queries.fa)
    if [ "\$n" -eq 0 ]; then
        echo "ERROR: no unaligned reads to BLAST for ${meta.id}" >&2
        exit 1
    fi
    echo "${meta.id}: \$n unaligned reads selected for BLAST (seed ${seed})" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqtk: \$(seqtk 2>&1 | sed -n 's/^Version: //p')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '>r1\\nACGT\\n' > ${prefix}.queries.fa
    printf '"%s":\\n    seqtk: stub\\n' "${task.process}" > versions.yml
    """
}
