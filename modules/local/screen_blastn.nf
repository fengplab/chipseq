/*
 * Alignment screen, BLAST option: megablast of unaligned reads against a local BLAST database (default core_nt).
 * Thresholds come from ext.args (--screen_blast_evalue, --screen_blast_max_targets).
 * BLASTDB points at the database folder so taxdb (organism names) is found.
 */
process SCREEN_BLASTN {
    tag "${meta.id}"
    label 'process_medium'

    conda "bioconda::blast=2.17.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7de8a915dc32a445b25cea285613ba057b541f3fc66b68e5b23ed3644983cbf6/data' :
        'community.wave.seqera.io/library/blast:2.17.0--a51b330429a7bfa2' }"

    input:
    tuple val(meta), path(queries)
    path db
    val dbname

    output:
    tuple val(meta), path("*.blastn.tsv"), emit: tsv
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -euo pipefail
    export BLASTDB=\$PWD/${db}
    blastn \\
        -task megablast \\
        -db ${db}/${dbname} \\
        -query ${queries} \\
        -outfmt "6 qseqid sseqid pident length evalue bitscore staxids sscinames sskingdoms stitle" \\
        -num_threads ${task.cpus} \\
        ${args} \\
        -out ${prefix}.blastn.tmp
    mv ${prefix}.blastn.tmp ${prefix}.blastn.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$(blastn -version 2>&1 | sed -n 's/^blastn: //p' | sed 's/+\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'r1\\tgi|1\\t100.0\\t4\\t0.01\\t8.0\\t9606\\tHomo sapiens\\tEukaryota\\tstub\\n' > ${prefix}.blastn.tsv
    printf '"%s":\\n    blast: stub\\n' "${task.process}" > versions.yml
    """
}
