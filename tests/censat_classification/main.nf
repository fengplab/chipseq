// Test harness: CenSat reclassification and secondary classes, through both readers, and the primary-class blacklist.
//   raw CenSat BED                      -> FEATURES_TO_BED                     (BED path; also writes the summary)
//   raw CenSat BigBed (bed9, no class)  -> BIGBED_TO_BED                       (BigBed supplied by the user)
//   FEATURES_TO_BED output as bed6+2 BB -> BIGBED_TO_BED                       (BigBed made by the pipeline)
//   FEATURES_TO_BED output              -> CENSAT_BLACKLIST                    (primary classes only)
include { FEATURES_TO_BED                      } from '../../modules/local/features_to_bed'
include { BIGBED_TO_BED as RAW_BIGBED_TO_BED   } from '../../modules/local/bigbed_to_bed'
include { BIGBED_TO_BED as PIPE_BIGBED_TO_BED  } from '../../modules/local/bigbed_to_bed'
include { CENSAT_BLACKLIST                     } from '../../modules/local/censat_blacklist'

def f(name) {
    return file("${params.fixture}/${name}", checkIfExists: true)
}

workflow {
    def sizes = channel.value(f('genome.sizes'))
    def cmap  = file(params.censat_class_map, checkIfExists: true)
    FEATURES_TO_BED ( channel.of([ [ id: 'censat' ], f('censat.bed') ]), sizes, [], cmap )
    RAW_BIGBED_TO_BED ( channel.of([ [ id: 'censat' ], f('censat_raw.bb') ]), sizes, [], cmap )
    PIPE_BIGBED_TO_BED ( channel.of([ [ id: 'censat' ], f('censat_pipeline.bb') ]), sizes, [], cmap )
    CENSAT_BLACKLIST ( FEATURES_TO_BED.out.bed, sizes, [], params.censat_blacklist_classes, 0 )
}
