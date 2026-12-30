// Test harness: samplesheets split by control, holding replicate numbers with gaps (e.g. 1 and 3).
// Runs the pipeline's own INPUT_CHECK subworkflow (SAMPLESHEET_CHECK + bin/check_samplesheet.py), then the
// workflow's run-merge, IP/control pairing and consensus grouping steps. Those three blocks are copied from
// workflows/chipseq.nf and subworkflows/local/bed_consensus_quantify_qc_bedtools_featurecounts_deseq2.nf;
// run_test.sh fails if the copies no longer match the pipeline code. The FASTQs stand in for BAMs.
include { INPUT_CHECK } from '../../subworkflows/local/input_check'

workflow {
    INPUT_CHECK (
        file(params.input, checkIfExists: true),
        params.seq_center
    )

    // workflows/chipseq.nf: MODULE: Merge resequenced BAM files
    INPUT_CHECK.out.reads
        .map {
            meta, bam ->
                def meta_clone = meta.clone()
                meta_clone.remove('read_group')
                meta_clone.id = meta_clone.id - ~/_T\d+$/
                [ meta_clone, bam ]
        }
        .groupTuple(by: [0])
        .map {
            meta, bam ->
                [ meta, bam.flatten() ]
        }
        .map { meta, bam -> [ meta, bam[0], bam[0] ] }
        .set { ch_genome_bam_bai }

    // workflows/chipseq.nf: Create channels: [ meta, [ ip_bam, control_bam ] [ ip_bai, control_bai ] ]
    ch_genome_bam_bai
        .map {
            meta, bam, bai ->
                meta.control ? null : [ meta.id, [ bam ] , [ bai ] ]
        }
        .set { ch_control_bam_bai }

    ch_genome_bam_bai
        .map {
            meta, bam, bai ->
                meta.control ? [ meta.control, meta, [ bam ], [ bai ] ] : null
        }
        .combine(ch_control_bam_bai, by: 0)
        .map { it -> [ it[1] , it[2] + it[4], it[3] + it[5] ] }
        .set { ch_ip_control_bam_bai }

    // Library IDs after the run merge (these become every per-library file name)
    ch_genome_bam_bai
        .map { meta, bam, bai -> "${meta.id}\t${meta.control ?: ''}\t${bam.name}" }
        .collectFile(name: 'libraries.tsv', newLine: true, sort: true, storeDir: params.outdir)

    // IP/control pairs as handed to MACS3 and plotFingerprint
    ch_ip_control_bam_bai
        .map { meta, bams, bais -> "${meta.id}\t${meta.control}\t${bams.collect { it.name }.join(',')}" }
        .collectFile(name: 'pairs.tsv', newLine: true, sort: true, storeDir: params.outdir)

    // bed_consensus_quantify_qc_bedtools_featurecounts_deseq2.nf: consensus grouping by antibody
    ch_ip_control_bam_bai
        .map { meta, bams, bais -> [ meta, bams[0] ] }
        .set { ch_peaks }
    ch_peaks
        .map {
            meta, peak ->
                [ meta.antibody, meta.id - ~/_REP\d+$/, peak ]
        }
        .groupTuple()
        .map {
            antibody, groups, peaks ->
                [
                    antibody,
                    groups.groupBy().collectEntries { [(it.key) : it.value.size()] },
                    peaks
                ]
        }
        .map {
            antibody, groups, peaks ->
                def meta_new = [:]
                meta_new.id = antibody
                meta_new.multiple_groups = groups.size() > 1
                meta_new.replicates_exist = groups.max { it.value }.value > 1
                [ meta_new, peaks ]
        }
        .map { meta, peaks -> "${meta.id}\tmultiple_groups=${meta.multiple_groups}\treplicates_exist=${meta.replicates_exist}\tn=${peaks.size()}" }
        .collectFile(name: 'consensus.tsv', newLine: true, sort: true, storeDir: params.outdir)
}
