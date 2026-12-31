// Test harness: the effective genome size must reach MACS3 as a value, so that every IP gets a MACS3 task.
// Runs the pipeline's GENOME_INCLUDE_FASTA (stub), KHMER_UNIQUEKMERS (stand-in unique-kmers.py on PATH) and
// MACS3_CALLPEAK (stub) on 3 IPs that share one input. The genome-size block is copied from workflows/chipseq.nf;
// run_test.sh fails if the copy no longer matches the pipeline code.
include { GENOME_INCLUDE_FASTA } from '../../modules/local/genome_include_fasta'
include { KHMER_UNIQUEKMERS    } from '../../modules/nf-core/khmer/uniquekmers/main'
include { MACS3_CALLPEAK       } from '../../modules/nf-core/macs3/callpeak/main'

workflow {
    def fx = "${projectDir}/fixture"
    // As in PREPARE_GENOME: the host FASTA is a value channel, the include-regions BED is a process output (queue)
    ch_host_fasta   = Channel.value(file("${fx}/host.fa", checkIfExists: true))
    ch_filtered_bed = Channel.of(file("${fx}/include_regions.bed", checkIfExists: true))
    ch_ip_control_bam = Channel.of(1, 2, 3).map { r ->
        [ [ id: "IPX_REP${r}", single_end: false, antibody: 'FLAG', control: 'INX_REP1' ],
          file("${fx}/ip.bam", checkIfExists: true), file("${fx}/input.bam", checkIfExists: true) ]
    }

    ch_versions = Channel.empty()

    // ---- copied from workflows/chipseq.nf (Calculute genome size with khmer) ----
    ch_macs_gsize = params.macs_gsize
    if (!params.macs_gsize) {
        // Effective genome size = distinct read-length k-mers of the host genome. With a blacklist (--blacklist and/or
        // --censat_blacklist_classes) or --exclude_contigs, count them only in the include regions that peak calling
        // sees: the host sequence minus those regions, one FASTA record per region.
        ch_gsize_fasta = ch_host_fasta
        if (params.blacklist || params.censat_blacklist_classes || params.exclude_contigs) {
            GENOME_INCLUDE_FASTA (
                ch_host_fasta,
                ch_filtered_bed
            )
            ch_gsize_fasta = GENOME_INCLUDE_FASTA.out.fasta
            ch_versions = ch_versions.mix(GENOME_INCLUDE_FASTA.out.versions)
        }
        KHMER_UNIQUEKMERS (
            ch_gsize_fasta,
            params.read_length
        )
        // As a value channel: MACS3_CALLPEAK reads it once per IP. A one-item queue channel (as when the
        // include-regions BED, a process output, feeds GENOME_INCLUDE_FASTA) would let only one IP be called.
        ch_macs_gsize = KHMER_UNIQUEKMERS.out.kmers.map { it.text.trim() }.collect().map { it[0] }
    }
    // ---- end of copy ----

    MACS3_CALLPEAK ( ch_ip_control_bam, ch_macs_gsize )
    MACS3_CALLPEAK.out.peak
        .map { meta, peak -> meta.id }
        .collectFile(name: 'macs3_tasks.txt', newLine: true, sort: true, storeDir: params.outdir)
}
