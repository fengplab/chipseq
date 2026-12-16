// Test harness: CenSat reclassification, secondary classes and secondary-class rules, and the primary-class blacklist.
//   raw CenSat BED                         -> FEATURES_TO_BED                            (BED source)
//   raw CenSat BigBed (bed9, no class)     -> BIGBED_TO_SOURCE_BED -> RAW_FEATURES_TO_BED (user BigBed)
//   old pipeline BigBed (family = name)    -> BIGBED_TO_SOURCE_BED -> OLD_FEATURES_TO_BED (BigBed from an older run)
//   FEATURES_TO_BED output as bed6+2 BB    -> BIGBED_TO_BED                               (BigBed made by the pipeline)
//   FEATURES_TO_BED output                 -> CENSAT_BLACKLIST                            (primary classes only)
// --raw_into_bigbed_to_bed: pass the raw BigBed straight to BIGBED_TO_BED, which must stop with an error.
include { FEATURES_TO_BED                           } from '../../modules/local/features_to_bed'
include { FEATURES_TO_BED as RAW_FEATURES_TO_BED    } from '../../modules/local/features_to_bed'
include { FEATURES_TO_BED as OLD_FEATURES_TO_BED    } from '../../modules/local/features_to_bed'
include { BIGBED_TO_SOURCE_BED as RAW_BIGBED_SOURCE } from '../../modules/local/bigbed_to_source_bed'
include { BIGBED_TO_SOURCE_BED as OLD_BIGBED_SOURCE } from '../../modules/local/bigbed_to_source_bed'
include { BIGBED_TO_BED as PIPE_BIGBED_TO_BED       } from '../../modules/local/bigbed_to_bed'
include { CENSAT_BLACKLIST                          } from '../../modules/local/censat_blacklist'

def f(name) {
    return file("${params.fixture}/${name}", checkIfExists: true)
}

workflow {
    def sizes = channel.value(f('genome.sizes'))
    def cmap  = file(params.censat_class_map, checkIfExists: true)
    def rules = params.censat_secondary_rules ? file(params.censat_secondary_rules, checkIfExists: true) : []
    if (params.raw_into_bigbed_to_bed) {
        PIPE_BIGBED_TO_BED ( channel.of([ [ id: 'censat' ], f('censat_raw.bb') ]), sizes, [] )
    } else {
        FEATURES_TO_BED ( channel.of([ [ id: 'censat' ], f('censat.bed') ]), sizes, [], cmap, rules )
        RAW_BIGBED_SOURCE ( channel.of([ [ id: 'censat' ], f('censat_raw.bb') ]) )
        RAW_FEATURES_TO_BED ( RAW_BIGBED_SOURCE.out.bed, sizes, [], cmap, rules )
        OLD_BIGBED_SOURCE ( channel.of([ [ id: 'censat' ], f('censat_old_pipeline.bb') ]) )
        OLD_FEATURES_TO_BED ( OLD_BIGBED_SOURCE.out.bed, sizes, [], cmap, rules )
        PIPE_BIGBED_TO_BED ( channel.of([ [ id: 'censat' ], f('censat_pipeline.bb') ]), sizes, [] )
        CENSAT_BLACKLIST ( FEATURES_TO_BED.out.bed, sizes, [], params.censat_blacklist_classes, 0 )
    }
}
