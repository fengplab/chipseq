//
// Alignment screen, one subsample per sequencing run:
//   SCREEN_SUBSAMPLE (count + random subsample) -> TRIMGALORE (main workflow's settings, unless --skip_trimming)
//   -> BOWTIE2_ALIGN (main workflow's settings) -> SCREEN_CONTIG_COUNTS -> SCREEN_RUN_STATS (rate, SE, decision)
// meta.attempt (1 or 2) and meta.seed are set by the caller. Included twice (first sample, re-sample).
//

include { SCREEN_SUBSAMPLE     } from '../../modules/local/screen_subsample'
include { TRIMGALORE           } from '../../modules/nf-core/trimgalore/main'
include { BOWTIE2_ALIGN        } from '../../modules/nf-core/bowtie2/align/main'
include { SCREEN_CONTIG_COUNTS } from '../../modules/local/screen_contig_counts'
include { SCREEN_RUN_STATS     } from '../../modules/local/screen_run_stats'

workflow SCREEN_SUBSAMPLE_ALIGN {
    take:
    ch_reads     // channel: [ val(meta), [ reads ] ] with meta.attempt, meta.seed, meta.library
    ch_index     // channel: [ val(meta), index ]
    ch_fasta     // channel: [ val(meta), fasta ]
    ch_viral     // value  : viral_contigs.tsv or []
    ch_excluded  // value  : excluded_contigs.txt or []

    main:
    ch_versions = Channel.empty()

    SCREEN_SUBSAMPLE ( ch_reads, params.screen_reads )
    ch_versions = ch_versions.mix(SCREEN_SUBSAMPLE.out.versions.first())

    ch_trimmed = SCREEN_SUBSAMPLE.out.reads
    if (!params.skip_trimming) {
        TRIMGALORE ( SCREEN_SUBSAMPLE.out.reads )
        ch_trimmed  = TRIMGALORE.out.reads
        ch_versions = ch_versions.mix(TRIMGALORE.out.versions.first())
    }

    // unaligned reads are kept for the BLAST option
    BOWTIE2_ALIGN ( ch_trimmed, ch_index, ch_fasta, true, false )
    ch_versions = ch_versions.mix(BOWTIE2_ALIGN.out.versions.first())

    SCREEN_CONTIG_COUNTS ( BOWTIE2_ALIGN.out.bam )
    ch_versions = ch_versions.mix(SCREEN_CONTIG_COUNTS.out.versions.first())

    SCREEN_SUBSAMPLE.out.counts
        .join(BOWTIE2_ALIGN.out.log, failOnMismatch: true)
        .join(SCREEN_CONTIG_COUNTS.out.counts, failOnMismatch: true)
        .set { ch_stats_input }

    SCREEN_RUN_STATS (
        ch_stats_input,
        ch_viral,
        ch_excluded,
        params.screen_reads,
        params.screen_min_align_pct,
        params.screen_resample_z
    )
    ch_versions = ch_versions.mix(SCREEN_RUN_STATS.out.versions.first())

    emit:
    stats     = SCREEN_RUN_STATS.out.stats    // channel: [ val(meta), stats.tsv ]
    unaligned = BOWTIE2_ALIGN.out.fastq       // channel: [ val(meta), [ unaligned fastq.gz ] ]
    versions  = ch_versions                   // channel: [ versions.yml ]
}
