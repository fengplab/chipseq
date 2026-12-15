// Test harness: CENSAT_BLACKLIST -> GENOME_BLACKLIST_REGIONS -> GENOME_INCLUDE_FASTA on tests/censat_blacklist fixture.
include { CENSAT_BLACKLIST         } from '../../modules/local/censat_blacklist'
include { GENOME_BLACKLIST_REGIONS } from '../../modules/local/genome_blacklist_regions'
include { GENOME_INCLUDE_FASTA     } from '../../modules/local/genome_include_fasta'

def f(name) {
    return file("${params.fixture}/${name}", checkIfExists: true)
}

workflow {
    def sizes = channel.value(f('genome.sizes'))
    CENSAT_BLACKLIST (
        channel.of([ [ id: 'censat' ], f('censat.bed') ]),
        sizes,
        params.with_blacklist ? f('blacklist.bed') : [],
        params.censat_blacklist_classes,
        params.censat_blacklist_pad
    )
    GENOME_BLACKLIST_REGIONS ( sizes, CENSAT_BLACKLIST.out.bed, f('exclude_contigs.txt') )
    GENOME_INCLUDE_FASTA ( f('host.fa'), GENOME_BLACKLIST_REGIONS.out.bed )
}
