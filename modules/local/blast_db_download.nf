/*
 * Download a pre-formatted NCBI BLAST database (default core_nt) plus taxdb (organism names) with NCBI's
 * update_blastdb.pl, into <store_parent>/<dbname> (storeDir): the folder appears only after the download and checks
 * succeed, and a later run finds it and skips this step. Needs internet access from the task.
 * The size of every available database is logged first (available_databases.txt, kept with the database).
 * Image pinned as in the nf-core blast modules (BLAST+ 2.17.0, Seqera community image; Singularity by digest).
 */
process BLAST_DB_DOWNLOAD {
    tag "${dbname}"
    label 'process_single'
    storeDir "${store_parent}"

    conda "bioconda::blast=2.17.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7de8a915dc32a445b25cea285613ba057b541f3fc66b68e5b23ed3644983cbf6/data' :
        'community.wave.seqera.io/library/blast:2.17.0--a51b330429a7bfa2' }"

    input:
    tuple val(store_parent), val(dbname)

    output:
    path "${dbname}", emit: db

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    set -euo pipefail
    mkdir download
    cd download
    echo "update_blastdb.pl version: \$(update_blastdb.pl --version)" | tee download_log.txt
    echo "Available NCBI BLAST databases (name, description, size in GB, last update):" | tee -a download_log.txt
    update_blastdb.pl --showall pretty --source ncbi | tee available_databases.txt
    echo "Downloading ${dbname} and taxdb from NCBI into \$PWD (\$(date -u +%Y-%m-%dT%H:%M:%SZ))" | tee -a download_log.txt
    update_blastdb.pl --source ncbi --decompress ${dbname} taxdb 2>&1 | tee -a download_log.txt
    if [ ! -s taxdb.btd ]; then
        echo "ERROR: taxdb.btd missing after the download" >&2
        exit 1
    fi
    blastdbcmd -db ${dbname} -info > ${dbname}.info.txt
    cat ${dbname}.info.txt | tee -a download_log.txt
    echo "Finished \$(date -u +%Y-%m-%dT%H:%M:%SZ); \$(du -sh . | cut -f 1) on disk" | tee -a download_log.txt
    cd ..
    mv download ${dbname}
    """

    stub:
    """
    mkdir ${dbname}
    touch ${dbname}/${dbname}.nal ${dbname}/taxdb.btd
    """
}
