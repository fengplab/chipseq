//
// Allo QC (--run_allo_qc): how Allo's placement of multi-mapped read pairs changes the share of pairs in each CenSat
// class, compared with unique-only, upper-bound, uniform random (n seeded replicates) and first-listed placement.
//
// per sequencing run: candidate BAM (Bowtie2 -k, grouped by name) -> ALLO_QC_FRAGMENTS (candidates)
//                     Allo BAM                                    -> ALLO_QC_FRAGMENTS (allo)
// per library       : runs concatenated -> ALLO_QC_LABEL (bedtools, CenSat) -> ALLO_QC_TALLY
//

include { ALLO_QC_FRAGMENTS as ALLO_QC_FRAGMENTS_CANDIDATES } from '../../modules/local/allo_qc_fragments'
include { ALLO_QC_FRAGMENTS as ALLO_QC_FRAGMENTS_ALLO       } from '../../modules/local/allo_qc_fragments'
include { ALLO_QC_LABEL                                     } from '../../modules/local/allo_qc_label'
include { ALLO_QC_TALLY                                     } from '../../modules/local/allo_qc_tally'

//
// [ meta(run), file ] per sequencing run -> [ meta(library), [ files sorted by name ] ]
//
def groupRunsByLibrary(ch) {
    return ch
        .map { meta, f ->
            def m = meta.clone()
            m.remove('read_group')
            m.id = m.id - ~/_T\d+$/
            [ m, f ]
        }
        .groupTuple(by: [0])
        .map { meta, files -> [ meta, files.flatten().sort { file -> file.name } ] }
}

workflow BAM_ALLO_QC_CENSAT {
    take:
    ch_candidates_bam // channel: [ val(meta), bam ]  per run, Bowtie2 -k output grouped by read name
    ch_allo_bam       // channel: [ val(meta), bam ]  per run, Allo output
    ch_censat_bed     // channel: path(bed)          CenSat BED8 on the genome's chromosome names
    allo_qc_header    // file   : MultiQC custom-content header

    main:

    ch_versions = channel.empty()

    ALLO_QC_FRAGMENTS_CANDIDATES ( ch_candidates_bam, 'candidates' )
    ALLO_QC_FRAGMENTS_ALLO       ( ch_allo_bam,       'allo'       )
    ch_versions = ch_versions.mix(ALLO_QC_FRAGMENTS_CANDIDATES.out.versions.first())

    // Runs -> library, as the pipeline merges them (meta.id without '_T<n>'); identity from the samplesheet meta
    ch_frags = groupRunsByLibrary(ALLO_QC_FRAGMENTS_CANDIDATES.out.bed)
        .join(groupRunsByLibrary(ALLO_QC_FRAGMENTS_ALLO.out.bed), failOnMismatch: true, failOnDuplicate: true)
    ch_counts = groupRunsByLibrary(ALLO_QC_FRAGMENTS_CANDIDATES.out.counts.mix(ALLO_QC_FRAGMENTS_ALLO.out.counts))

    ALLO_QC_LABEL ( ch_frags, ch_censat_bed )
    ch_versions = ch_versions.mix(ALLO_QC_LABEL.out.versions.first())

    ALLO_QC_TALLY (
        ALLO_QC_LABEL.out.bed.join(ch_counts, failOnMismatch: true, failOnDuplicate: true)
    )
    ch_versions = ch_versions.mix(ALLO_QC_TALLY.out.versions.first())

    ALLO_QC_TALLY
        .out
        .mqc
        .map { meta, tsv -> tsv }
        .collectFile(name: 'allo_qc_censat_mqc.tsv', seed: allo_qc_header.text, sort: true, storeDir: "${params.outdir}/${params.aligner}/library/allo/qc")
        .set { ch_allo_qc_multiqc }

    emit:
    censat   = ALLO_QC_TALLY.out.censat  // channel: [ val(meta), tsv ]
    gaps     = ALLO_QC_TALLY.out.gaps    // channel: [ val(meta), tsv ]
    summary  = ALLO_QC_TALLY.out.summary // channel: [ val(meta), tsv ]
    multiqc  = ch_allo_qc_multiqc        // channel: path(tsv)
    versions = ch_versions               // channel: [ versions.yml ]
}
