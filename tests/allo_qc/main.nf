// Test harness for subworkflows/local/bam_allo_qc_censat.nf: two sequencing runs of one library.
// Real run: tests/allo_qc/run_nextflow_test.sh. Stub run: add -stub-run.
include { BAM_ALLO_QC_CENSAT } from '../../subworkflows/local/bam_allo_qc_censat'

workflow {
    def runs = channel.of(1, 2).map { i -> [ [ id: "S1_REP1_T${i}", single_end: false, read_group: "rg${i}" ], i ] }
    BAM_ALLO_QC_CENSAT (
        runs.map { meta, i -> [ meta, file("${params.fixture}/S1_REP1_T${i}.candidates.bam", checkIfExists: true) ] },
        runs.map { meta, i -> [ meta, file("${params.fixture}/S1_REP1_T${i}.allo.bam", checkIfExists: true) ] },
        channel.value(file("${params.fixture}/censat.bed", checkIfExists: true)),
        file("${projectDir}/../../assets/multiqc/allo_qc_header.txt", checkIfExists: true)
    )
}
