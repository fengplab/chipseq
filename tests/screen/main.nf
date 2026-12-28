// Test harness: the alignment screen (workflows/screen_alignment.nf) on a synthetic fixture, with the real
// conf/modules.config so Trim Galore and Bowtie2 get the main workflow's settings.
include { SCREEN_ALIGNMENT } from '../../workflows/screen_alignment'

workflow {
    SCREEN_ALIGNMENT (
        channel.value(file(params.input, checkIfExists: true)),
        channel.value([ [:], file(params.bowtie2_index, checkIfExists: true) ]),
        channel.value(file(params.fasta, checkIfExists: true)),
        channel.of(file(params.viral_contigs, checkIfExists: true)),
        channel.of(file(params.excluded_contigs, checkIfExists: true))
    )
}
