/*
 * Alignment screen: count the fragments of one sequencing run and draw a random subsample of them, in one pass
 * over each FASTQ. Paired-end: R1 and R2 are sampled with the same seed (seqtk draws the same record positions from
 * files with the same number of records); the mate names are checked afterwards.
 * Image pinned as in the nf-core seqtk/sample module (seqtk 1.4, Seqera community image; Singularity by digest).
 */
process SCREEN_SUBSAMPLE {
    tag "${meta.id} attempt ${meta.attempt}"
    label 'process_single'

    conda "bioconda::seqtk=1.4"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2d/2dae00435c9dff9202076069bf0d252db26a3e8c708741f17b5fbd053886ff9a/data' :
        'community.wave.seqera.io/library/seqtk:1.4--3fa479d3961a5b8d' }"

    input:
    tuple val(meta), path(reads)
    val n_fragments

    output:
    tuple val(meta), path("*.sub_{1,2}.fastq.gz"), emit: reads
    tuple val(meta), path("*.subsample.tsv")     , emit: counts
    path "versions.yml"                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix    = task.ext.prefix ?: "${meta.id}.a${meta.attempt}"
    def r2_sample = meta.single_end ? '' : "count_and_sample ${reads[1]} ${prefix}.sub_2.fastq.gz r2.count"
    def pe        = meta.single_end ? 'false' : 'true'
    """
    set -euo pipefail
    # One pass per file: awk passes the records through and counts them (4 lines per FASTQ record); seqtk samples.
    count_and_sample () {
        gzip -dc "\$1" \\
            | awk -v out="\$3" -v f="\$1" '{ print } END { if (NR % 4) { print "ERROR: " f " has " NR " lines, not a multiple of 4" > "/dev/stderr"; exit 1 } print NR / 4 > out }' \\
            | seqtk sample -s ${meta.seed} - ${n_fragments} \\
            | gzip -c > "\$2"
    }
    count_and_sample ${reads[0]} ${prefix}.sub_1.fastq.gz r1.count
    ${r2_sample}
    total=\$(cat r1.count)
    sampled=\$(gzip -dc ${prefix}.sub_1.fastq.gz | awk 'END { print NR / 4 }')
    if [ "${pe}" = "true" ]; then
        if [ "\$(cat r2.count)" != "\$total" ]; then
            echo "ERROR: ${reads[0]} has \$total reads but ${reads[1]} has \$(cat r2.count)" >&2
            exit 1
        fi
        # Mates must stay paired: same read names in the same order (name cut at the first space; /1 and /2 removed)
        gzip -dc ${prefix}.sub_1.fastq.gz | awk 'NR % 4 == 1 { sub(/[ \\t].*/, ""); sub(/\\/[12]\$/, ""); print }' > r1.names
        gzip -dc ${prefix}.sub_2.fastq.gz | awk 'NR % 4 == 1 { sub(/[ \\t].*/, ""); sub(/\\/[12]\$/, ""); print }' > r2.names
        if ! cmp -s r1.names r2.names; then
            echo "ERROR: subsampled R1 and R2 read names differ for ${meta.id}" >&2
            exit 1
        fi
    fi
    if [ "\$sampled" -eq 0 ]; then
        echo "ERROR: no reads in ${reads[0]}" >&2
        exit 1
    fi
    echo "${meta.id} attempt ${meta.attempt}: \$sampled of \$total fragments sampled (seed ${meta.seed})" >&2
    printf 'total_fragments\\tsampled_fragments\\n%s\\t%s\\n' "\$total" "\$sampled" > ${prefix}.subsample.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqtk: \$(seqtk 2>&1 | sed -n 's/^Version: //p')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.a${meta.attempt}"
    def r2     = meta.single_end ? '' : "echo | gzip -c > ${prefix}.sub_2.fastq.gz"
    """
    echo | gzip -c > ${prefix}.sub_1.fastq.gz
    ${r2}
    printf 'total_fragments\\tsampled_fragments\\n1000\\t100\\n' > ${prefix}.subsample.tsv
    printf '"%s":\\n    seqtk: stub\\n' "${task.process}" > versions.yml
    """
}
