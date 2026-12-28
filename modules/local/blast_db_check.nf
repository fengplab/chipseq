/*
 * Check a BLAST database folder before any search: blastdbcmd must read <db>/<dbname>, and taxdb (organism names)
 * must be present. Writes the database description (release date, sequences, letters) for the run record.
 */
process BLAST_DB_CHECK {
    tag "${dbname}"
    label 'process_single'

    conda "bioconda::blast=2.17.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7de8a915dc32a445b25cea285613ba057b541f3fc66b68e5b23ed3644983cbf6/data' :
        'community.wave.seqera.io/library/blast:2.17.0--a51b330429a7bfa2' }"

    input:
    tuple val(db_path), path(db)
    val dbname

    output:
    val db_path                     , emit: db_path
    path "${dbname}.blastdb_info.txt", emit: info
    path "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    set -euo pipefail
    if [ ! -s ${db}/taxdb.btd ]; then
        echo "ERROR: ${db_path} has no taxdb.btd (organism names). Delete the folder to download it again, or set --screen_blast_db elsewhere." >&2
        exit 1
    fi
    echo "BLAST database: ${db_path}/${dbname}" > ${dbname}.blastdb_info.txt
    blastdbcmd -db ${db}/${dbname} -info >> ${dbname}.blastdb_info.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$(blastdbcmd -version 2>&1 | sed -n 's/^blastdbcmd: //p' | sed 's/+\$//')
    END_VERSIONS
    """

    stub:
    """
    echo "BLAST database: ${db_path}/${dbname} (stub)" > ${dbname}.blastdb_info.txt
    printf '"%s":\\n    blast: stub\\n' "${task.process}" > versions.yml
    """
}
