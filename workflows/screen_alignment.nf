/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ALIGNMENT SCREEN (--screen)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Same samplesheet, reference and trimming/Bowtie2 settings as the main workflow, on a random subsample of each
    sequencing run (--screen_reads, default 100,000 fragments):

    1. first subsample (seed --screen_seed) -> trim -> align -> % proper pairs aligned (single-end: % aligned), SE
    2. a run that fails within --screen_resample_z standard errors of --screen_min_align_pct is subsampled again
       (seed --screen_seed + 1) and judged on the second subsample (PASS_ON_RESAMPLE / FAIL)
    3. run table + library table (pooled over runs; IP libraries flagged when their input fails)
    4. --screen_blast: unaligned reads of failing runs -> megablast against a local BLAST database (default core_nt),
       downloaded into --screen_blast_db first if it is not there
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { INPUT_CHECK                                     } from '../subworkflows/local/input_check'
include { SCREEN_SUBSAMPLE_ALIGN as SCREEN_FIRST_SAMPLE  } from '../subworkflows/local/screen_subsample_align'
include { SCREEN_SUBSAMPLE_ALIGN as SCREEN_SECOND_SAMPLE } from '../subworkflows/local/screen_subsample_align'
include { SCREEN_SUMMARY                                  } from '../modules/local/screen_summary'
include { SCREEN_BLAST_QUERIES                            } from '../modules/local/screen_blast_queries'
include { BLAST_DB_DOWNLOAD                               } from '../modules/local/blast_db_download'
include { BLAST_DB_CHECK                                  } from '../modules/local/blast_db_check'
include { SCREEN_BLASTN                                   } from '../modules/local/screen_blastn'
include { SCREEN_BLAST_SUMMARY                            } from '../modules/local/screen_blast_summary'

// Decision column of a SCREEN_RUN_STATS table (header + one row)
def screenDecision(stats) {
    def lines  = stats.readLines()
    def header = lines[0].split('\t') as List
    return lines[1].split('\t')[header.indexOf('decision')]
}

// A BLAST database folder is complete when it has the database alias/index and taxdb
def blastDbComplete(db, name) {
    return (db.resolve("${name}.nal").exists() || db.resolve("${name}.nin").exists()) && db.resolve('taxdb.btd').exists()
}

workflow SCREEN_ALIGNMENT {
    take:
    ch_input            // value: samplesheet
    ch_bowtie2_index    // channel: [ val(meta), index ]
    ch_fasta            // channel: fasta
    ch_viral_contigs    // channel: viral_contigs.tsv (empty without --viral_fasta)
    ch_excluded_contigs // channel: excluded_contigs.txt

    main:
    ch_versions = Channel.empty()

    if (params.aligner != 'bowtie2') {
        error("'--screen' reproduces the main workflow's Bowtie2 alignment, so it needs '--aligner bowtie2' (got '${params.aligner}').")
    }

    INPUT_CHECK ( ch_input, params.seq_center )
    ch_versions = ch_versions.mix(INPUT_CHECK.out.versions)

    // library = run id without its _T<n> suffix (the main workflow merges runs by this id)
    INPUT_CHECK.out.reads
        .map { meta, reads -> [ meta + [ library: meta.id - ~/_T\d+$/, antibody: meta.antibody ?: '', control: meta.control ?: '' ], reads ] }
        .set { ch_reads }

    def ch_fasta_meta = ch_fasta.map { [ [:], it ] }
    def ch_viral      = ch_viral_contigs.ifEmpty([]).first()
    def ch_excluded   = ch_excluded_contigs.ifEmpty([]).first()

    //
    // First subsample of every run
    //
    SCREEN_FIRST_SAMPLE (
        ch_reads.map { meta, reads -> [ meta + [ attempt: 1, seed: params.screen_seed ], reads ] },
        ch_bowtie2_index,
        ch_fasta_meta,
        ch_viral,
        ch_excluded
    )
    ch_versions = ch_versions.mix(SCREEN_FIRST_SAMPLE.out.versions)

    SCREEN_FIRST_SAMPLE.out.stats
        .map { meta, stats -> [ meta, screenDecision(stats) ] }
        .set { ch_first_decision }

    //
    // Second subsample (new seed) of runs that failed within z standard errors of the threshold
    //
    ch_first_decision
        .filter { meta, decision -> decision == 'RESAMPLE' }
        .map { meta, decision -> [ meta.id, meta ] }
        .join(ch_reads.map { meta, reads -> [ meta.id, reads ] }, failOnDuplicate: true)
        .map { id, meta, reads -> [ meta + [ attempt: 2, seed: params.screen_seed + 1 ], reads ] }
        .set { ch_resample }

    SCREEN_SECOND_SAMPLE (
        ch_resample,
        ch_bowtie2_index,
        ch_fasta_meta,
        ch_viral,
        ch_excluded
    )
    ch_versions = ch_versions.mix(SCREEN_SECOND_SAMPLE.out.versions)

    //
    // Run and library tables
    //
    SCREEN_SUMMARY (
        SCREEN_FIRST_SAMPLE.out.stats.mix(SCREEN_SECOND_SAMPLE.out.stats).map { meta, stats -> stats }.collect(),
        params.screen_min_align_pct
    )
    ch_versions = ch_versions.mix(SCREEN_SUMMARY.out.versions)

    //
    // BLAST the unaligned reads of runs that failed (on their last subsample)
    //
    if (params.screen_blast) {
        ch_first_decision
            .filter { meta, decision -> decision == 'FAIL' }
            .mix(
                SCREEN_SECOND_SAMPLE.out.stats
                    .map { meta, stats -> [ meta, screenDecision(stats) ] }
                    .filter { meta, decision -> decision == 'FAIL' }
            )
            .join(SCREEN_FIRST_SAMPLE.out.unaligned.mix(SCREEN_SECOND_SAMPLE.out.unaligned), failOnMismatch: false)
            .map { meta, decision, unaligned -> [ meta, unaligned ] }
            .set { ch_failed_unaligned }

        // Database: reuse a complete copy; otherwise download it (only once a run has failed). A folder that exists
        // but is incomplete is never overwritten.
        def db     = file(params.screen_blast_db)
        def dbname = params.screen_blast_db_name
        def ch_db_path
        if (blastDbComplete(db, dbname)) {
            ch_db_path = ch_failed_unaligned.first().map { db.toString() }
        } else if (db.exists()) {
            error("'--screen_blast_db ${db}' exists but does not hold a complete '${dbname}' database with taxdb (an interrupted download?). Delete the folder to download it again, or point --screen_blast_db elsewhere.")
        } else {
            log.info "BLAST database not found: '${dbname}' will be downloaded into ${db} if a run fails the screen."
            BLAST_DB_DOWNLOAD ( ch_failed_unaligned.first().map { [ db.parent.toString(), db.name ] } )
            ch_db_path = BLAST_DB_DOWNLOAD.out.db.map { it.toString() }
        }

        BLAST_DB_CHECK ( ch_db_path.map { [ it, file(it) ] }, dbname )
        ch_versions = ch_versions.mix(BLAST_DB_CHECK.out.versions)

        SCREEN_BLAST_QUERIES ( ch_failed_unaligned, params.screen_blast_reads, params.screen_seed )
        ch_versions = ch_versions.mix(SCREEN_BLAST_QUERIES.out.versions.first())

        SCREEN_BLASTN (
            SCREEN_BLAST_QUERIES.out.fasta,
            BLAST_DB_CHECK.out.db_path.map { file(it) }.first(),
            dbname
        )
        ch_versions = ch_versions.mix(SCREEN_BLASTN.out.versions.first())

        SCREEN_BLAST_SUMMARY ( SCREEN_BLAST_QUERIES.out.fasta.join(SCREEN_BLASTN.out.tsv, failOnMismatch: true) )
        ch_versions = ch_versions.mix(SCREEN_BLAST_SUMMARY.out.versions.first())

        SCREEN_BLAST_SUMMARY.out.tsv
            .map { meta, tsv -> tsv }
            .collectFile(name: 'screen_blast_organisms.tsv', keepHeader: true, skip: 1, sort: true, storeDir: "${params.outdir}/screen/blast")
    }

    //
    // Tool versions of the screen
    //
    ch_versions
        .unique()
        .collectFile(name: 'screen_software_versions.yml', sort: true, storeDir: "${params.outdir}/screen/pipeline_info")

    emit:
    runs      = SCREEN_SUMMARY.out.runs
    libraries = SCREEN_SUMMARY.out.libraries
    versions  = ch_versions
}
