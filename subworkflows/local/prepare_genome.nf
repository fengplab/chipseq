//
// Uncompress and prepare reference genome files
//

include {
    GUNZIP as GUNZIP_FASTA
    GUNZIP as GUNZIP_GTF
    GUNZIP as GUNZIP_GFF
    GUNZIP as GUNZIP_GENE_BED
    GUNZIP as GUNZIP_BLACKLIST
    GUNZIP as GUNZIP_VIRAL     } from '../../modules/nf-core/gunzip/main'

include {
    UNTAR as UNTAR_BWA_INDEX
    UNTAR as UNTAR_BOWTIE2_INDEX
    UNTAR as UNTAR_STAR_INDEX    } from '../../modules/nf-core/untar/main'

include { UNTARFILES           } from '../../modules/nf-core/untarfiles/main'
include { GFFREAD              } from '../../modules/nf-core/gffread/main'
include { CUSTOM_GETCHROMSIZES } from '../../modules/nf-core/custom/getchromsizes/main'
include { RENAME_CHROMS        } from '../../modules/local/rename_chroms'
include { COMBINE_VIRAL_GENOME } from '../../modules/local/combine_viral_genome'
include { BOWTIE2_INDEX_CHECK  } from '../../modules/local/bowtie2_index_check'
include { BWA_INDEX            } from '../../modules/nf-core/bwa/index/main'
include { BOWTIE2_BUILD        } from '../../modules/nf-core/bowtie2/build/main'
include { CHROMAP_INDEX        } from '../../modules/nf-core/chromap/index/main'

include { GTF2BED                  } from '../../modules/local/gtf2bed'
include { GENOME_BLACKLIST_REGIONS } from '../../modules/local/genome_blacklist_regions'
include { STAR_GENOMEGENERATE      } from '../../modules/local/star_genomegenerate'
include { BIGBED_TO_SOURCE_BED as CENSAT_BLACKLIST_BIGBED_TO_SOURCE } from '../../modules/local/bigbed_to_source_bed'
include { FEATURES_TO_BED as CENSAT_BLACKLIST_FEATURES_TO_BED } from '../../modules/local/features_to_bed'
include { CENSAT_BLACKLIST         } from '../../modules/local/censat_blacklist'

workflow PREPARE_GENOME {
    take:
    genome             //  string: genome name
    genomes            //     map: genome attributes
    prepare_tool_index // string  : tool to prepare index for
    fasta              //    path: path to genome fasta file
    gtf                //    file: /path/to/genome.gtf
    gff                //    file: /path/to/genome.gff
    blacklist          //    file: /path/to/blacklist.bed
    gene_bed           //    file: /path/to/gene.bed
    bwa_index          //    file: /path/to/bwa/index/
    bowtie2_index      //    file: /path/to/bowtie2/index/
    chromap_index      //    file: /path/to/chromap/index/
    star_index         //    file: /path/to/star/index/

    main:

    ch_versions = Channel.empty()

    //
    // Uncompress genome fasta file if required
    //
    ch_fasta = Channel.empty()
    if (fasta.endsWith('.gz')) {
        ch_fasta    = GUNZIP_FASTA ( [ [:], fasta ] ).gunzip.map{ it[1] }
        ch_versions = ch_versions.mix(GUNZIP_FASTA.out.versions)
    } else {
        ch_fasta = Channel.value(file(fasta))
    }

    //
    // Uncompress GTF annotation file or create from GFF3 if required
    //
    if (gtf) {
        if (gtf.endsWith('.gz')) {
            ch_gtf      = GUNZIP_GTF ( [ [:], gtf ] ).gunzip.map{ it[1] }
            ch_versions = ch_versions.mix(GUNZIP_GTF.out.versions)
        } else {
            ch_gtf = Channel.value(file(gtf))
        }
    } else if (gff) {
        if (gff.endsWith('.gz')) {
            ch_gff      = GUNZIP_GFF ( [ [:], gff ] ).gunzip.map{ it[1] }
            ch_versions = ch_versions.mix(GUNZIP_GFF.out.versions)
        } else {
            ch_gff = Channel.value(file(gff))
        }
        ch_gtf      = GFFREAD ( [ [:], ch_gff ] ).gtf
        ch_versions = ch_versions.mix(GFFREAD.out.versions)
    }

    //
    // Uncompress blacklist file if required
    //
    ch_blacklist = Channel.empty()
    if (blacklist) {
        if (blacklist.endsWith('.gz')) {
            ch_blacklist = GUNZIP_BLACKLIST ( [ [:], blacklist ] ).gunzip.map{ it[1] }
            ch_versions  = ch_versions.mix(GUNZIP_BLACKLIST.out.versions)
        } else {
            ch_blacklist = Channel.value(file(blacklist))
        }
    }

    //
    // Uncompress gene BED annotation file or create from GTF if required
    //

    // If --gtf is supplied along with --genome
    // Make gene bed from supplied --gtf instead of using iGenomes one automatically
    def make_bed = false
    if (!gene_bed) {
        make_bed = true
    } else if (genome && gtf) {
        if (genomes[ genome ].gtf != gtf) {
            make_bed = true
        }
    }

    if (make_bed) {
        ch_gene_bed = GTF2BED ( ch_gtf ).bed
        ch_versions = ch_versions.mix(GTF2BED.out.versions)
    } else {
        if (gene_bed.endsWith('.gz')) {
            ch_gene_bed = GUNZIP_GENE_BED ( [ [:], gene_bed ] ).gunzip.map{ it[1] }
            ch_versions = ch_versions.mix(GUNZIP_GENE_BED.out.versions)
        } else {
            ch_gene_bed = Channel.value(file(gene_bed))
        }
    }

    //
    // Optionally rename chromosomes (e.g. RefSeq 'NC_*' -> UCSC 'chr*') in the FASTA, GTF, gene BED and blacklist
    // before any index, chromosome sizes or downstream file is generated, so that every output uses the new names
    //
    ch_rename_reports = Channel.empty()
    if (params.chrom_alias) {
        def unwrap = { it instanceof List ? it[-1] : it }
        RENAME_CHROMS (
            ch_fasta.map { [ [ id:'fasta' ], unwrap(it) ] }
                .mix( ch_gtf.map { [ [ id:'gtf' ], unwrap(it) ] } )
                .mix( ch_gene_bed.map { [ [ id:'gene_bed' ], unwrap(it) ] } )
                .mix( ch_blacklist.map { [ [ id:'blacklist' ], unwrap(it) ] } ),
            file(params.chrom_alias, checkIfExists: true),
            params.chrom_alias_column
        )
        ch_versions       = ch_versions.mix(RENAME_CHROMS.out.versions.first())
        ch_rename_reports = RENAME_CHROMS.out.report
        RENAME_CHROMS.out.report
            .filter { meta, rep -> meta.id == 'fasta' }
            .subscribe { meta, rep ->
                if (!(rep.text =~ /\t(renamed|already_target)\t/)) {
                    log.warn "[--chrom_alias] none of the genome FASTA sequence names are in ${params.chrom_alias}; the original names were kept. Check that the alias table belongs to this assembly (set --chrom_names_strict true to stop the run instead)."
                }
            }

        def renamed  = RENAME_CHROMS.out.renamed.branch { meta, f ->
            fasta:     meta.id == 'fasta'
            gtf:       meta.id == 'gtf'
            gene_bed:  meta.id == 'gene_bed'
            blacklist: meta.id == 'blacklist'
        }
        ch_fasta     = renamed.fasta.map { it[1] }.collect().map { it[0] }
        ch_gtf       = renamed.gtf.map { it[1] }.collect().map { it[0] }
        ch_gene_bed  = renamed.gene_bed.map { it[1] }.collect().map { it[0] }
        ch_blacklist = renamed.blacklist.map { it[1] }
    }

    //
    // Optionally append viral genome(s) (--viral_fasta) to the renamed host genome. Everything below - chromosome
    // sizes, aligner index, peak FASTA extraction - then uses the combined genome; the viral sequences are left out of
    // the include-regions BED so the filtered BAM and all host analyses only contain host reads.
    //
    ch_host_fasta    = ch_fasta
    ch_viral_contigs = Channel.empty()
    if (params.viral_fasta) {
        def ch_viral = Channel.value(file(params.viral_fasta, checkIfExists: true))
        if (params.viral_fasta.toString().endsWith('.gz')) {
            ch_viral    = GUNZIP_VIRAL ( ch_viral.map { [ [:], it ] } ).gunzip.map { it[1] }
            ch_versions = ch_versions.mix(GUNZIP_VIRAL.out.versions)
        }
        COMBINE_VIRAL_GENOME ( ch_fasta, ch_viral )
        ch_fasta         = COMBINE_VIRAL_GENOME.out.fasta
        ch_viral_contigs = COMBINE_VIRAL_GENOME.out.contigs
        ch_versions      = ch_versions.mix(COMBINE_VIRAL_GENOME.out.versions)
    }

    //
    // Whole sequences to keep out of the filtered BAM: viral genomes and --exclude_contigs (e.g. chrM)
    //
    def exclude_names = params.exclude_contigs ? params.exclude_contigs.toString().tokenize(',')*.trim().findAll { it } : []
    ch_exclude = Channel.empty()
    if (params.viral_fasta || exclude_names) {
        ch_exclude = ch_viral_contigs
            .map { f -> f.readLines().findAll { it.trim() }.collect { it.tokenize('\t')[0] } }
            .ifEmpty([])
            .map { viral -> (viral + exclude_names).unique().join('\n') + '\n' }
            .collectFile(name: 'exclude_contigs.txt')
    }

    //
    // Create chromosome sizes file
    //
    CUSTOM_GETCHROMSIZES ( ch_fasta.map { [ [:], it ] } )
    ch_chrom_sizes = CUSTOM_GETCHROMSIZES.out.sizes.map { it[1] }
    ch_fai         = CUSTOM_GETCHROMSIZES.out.fai.map{ it[1] }
    ch_versions    = ch_versions.mix(CUSTOM_GETCHROMSIZES.out.versions)

    //
    // Optionally add CenSat classes to the blacklist (--censat_blacklist_classes; union with --blacklist).
    // CenSat is read exactly as for --annotate_features (normalised classes, names matched to this genome).
    //
    ch_censat_blacklist_report = Channel.empty()
    if (params.censat_blacklist_classes) {
        def ch_feature_alias = params.feature_chrom_alias ? file(params.feature_chrom_alias, checkIfExists: true) : []
        def ch_class_map     = params.censat_class_map ? file(params.censat_class_map, checkIfExists: true) : []
        def ch_sec_rules     = params.censat_secondary_rules ? file(params.censat_secondary_rules, checkIfExists: true) : []
        def ch_censat_source
        if (params.censat_bigbed) {
            // read back to BED and classified like a BED source (classes are made only by FEATURES_TO_BED)
            CENSAT_BLACKLIST_BIGBED_TO_SOURCE ( Channel.of([ [ id:'censat' ], file(params.censat_bigbed, checkIfExists: true) ]) )
            ch_censat_source = CENSAT_BLACKLIST_BIGBED_TO_SOURCE.out.bed
            ch_versions = ch_versions.mix(CENSAT_BLACKLIST_BIGBED_TO_SOURCE.out.versions)
        } else {
            ch_censat_source = Channel.of([ [ id:'censat' ], file(params.censat_bed, checkIfExists: true) ])
        }
        CENSAT_BLACKLIST_FEATURES_TO_BED (
            ch_censat_source,
            ch_chrom_sizes,
            ch_feature_alias,
            ch_class_map,
            ch_sec_rules
        )
        def ch_censat_features = CENSAT_BLACKLIST_FEATURES_TO_BED.out.bed
        ch_versions = ch_versions.mix(CENSAT_BLACKLIST_FEATURES_TO_BED.out.versions)
        CENSAT_BLACKLIST (
            ch_censat_features,
            ch_chrom_sizes,
            ch_blacklist.ifEmpty([]),
            params.censat_blacklist_classes,
            params.censat_blacklist_pad
        )
        ch_blacklist = CENSAT_BLACKLIST.out.bed
        ch_censat_blacklist_report = CENSAT_BLACKLIST.out.report
        ch_versions = ch_versions.mix(CENSAT_BLACKLIST.out.versions)
    }

    //
    // Prepare genome intervals for filtering by removing regions in blacklist file
    //
    ch_genome_filtered_bed = Channel.empty()

    GENOME_BLACKLIST_REGIONS (
        ch_chrom_sizes,
        ch_blacklist.ifEmpty([]),
        ch_exclude.ifEmpty([])
    )
    ch_genome_filtered_bed = GENOME_BLACKLIST_REGIONS.out.bed
    ch_versions = ch_versions.mix(GENOME_BLACKLIST_REGIONS.out.versions)

    //
    // Uncompress BWA index or generate from scratch if required
    //
    ch_bwa_index = Channel.empty()
    if (prepare_tool_index == 'bwa') {
        if (bwa_index) {
            if (bwa_index.endsWith('.tar.gz')) {
                ch_bwa_index = UNTAR_BWA_INDEX ( [ [:], bwa_index ] ).untar
                ch_versions  = ch_versions.mix(UNTAR_BWA_INDEX.out.versions)
            } else {
                ch_bwa_index = [ [:], file(bwa_index) ]
            }
        } else {
            ch_bwa_index = BWA_INDEX ( ch_fasta.map { [ [:], it ] } ).index
            ch_versions  = ch_versions.mix(BWA_INDEX.out.versions)
        }
    }

    //
    // Uncompress Bowtie2 index or generate from scratch if required
    //
    ch_bowtie2_index = Channel.empty()
    if (prepare_tool_index == 'bowtie2') {
        if (bowtie2_index) {
            if (bowtie2_index.endsWith('.tar.gz')) {
                ch_bowtie2_index = UNTAR_BOWTIE2_INDEX ( [ [:], bowtie2_index ] ).untar
                ch_versions  = ch_versions.mix(UNTAR_BOWTIE2_INDEX.out.versions)
            } else {
                ch_bowtie2_index = Channel.value([ [:], file(bowtie2_index) ])
            }
            //
            // A pre-built index used with --viral_fasta must contain the viral sequences: check before aligning
            //
            if (params.viral_fasta) {
                BOWTIE2_INDEX_CHECK ( ch_bowtie2_index, ch_fai )
                ch_versions      = ch_versions.mix(BOWTIE2_INDEX_CHECK.out.versions)
                ch_bowtie2_index = ch_bowtie2_index
                    .combine(BOWTIE2_INDEX_CHECK.out.report)
                    .map { meta, index, report -> [ meta, index ] }
                    .first()
            }
        } else {
            ch_bowtie2_index = BOWTIE2_BUILD ( ch_fasta.map { [ [:], it ] } ).index
            ch_versions      = ch_versions.mix(BOWTIE2_BUILD.out.versions)
        }
    }

    //
    // Uncompress CHROMAP index or generate from scratch if required
    //
    ch_chromap_index = Channel.empty()
    if (prepare_tool_index == 'chromap') {
        if (chromap_index) {
            if (chromap_index.endsWith('.tar.gz')) {
                ch_chromap_index = UNTARFILES ( [ [:], chromap_index ] ).files
                ch_versions  = ch_versions.mix(UNTARFILES.out.versions)
            } else {
                ch_chromap_index = [ [:], file(chromap_index) ]
            }
        } else {
            ch_chromap_index = CHROMAP_INDEX ( ch_fasta.map { [ [:], it ] } ).index
            ch_versions  = ch_versions.mix(CHROMAP_INDEX.out.versions)
        }
    }

    //
    // Uncompress STAR index or generate from scratch if required
    //
    ch_star_index = Channel.empty()
    if (prepare_tool_index == 'star') {
        if (star_index) {
            if (star_index.endsWith('.tar.gz')) {
                ch_star_index = UNTAR_STAR_INDEX ( [ [:], star_index ] ).untar.map{ it[1] }
                ch_versions   = ch_versions.mix(UNTAR_STAR_INDEX.out.versions)
            } else {
                ch_star_index = Channel.value(file(star_index))
            }
        } else {
            ch_star_index = STAR_GENOMEGENERATE ( ch_fasta, ch_gtf ).index
            ch_versions   = ch_versions.mix(STAR_GENOMEGENERATE.out.versions)
        }
    }

    emit:
    rename_reports   = ch_rename_reports             // channel: [ val(meta), tsv ]
    fasta         = ch_fasta                  //    path: genome.fasta (host + viral genomes with --viral_fasta)
    host_fasta    = ch_host_fasta             //    path: host genome.fasta (renamed, without viral genomes)
    viral_contigs = ch_viral_contigs          //    path: viral_contigs.tsv (name, length, description)
    excluded_contigs = GENOME_BLACKLIST_REGIONS.out.excluded // path: excluded_contigs.txt (name, length): viral + --exclude_contigs
    fai           = ch_fai                    //    path: genome.fai
    gtf           = ch_gtf                    //    path: genome.gtf
    gene_bed      = ch_gene_bed               //    path: gene.bed
    chrom_sizes   = ch_chrom_sizes            //    path: genome.sizes
    filtered_bed  = ch_genome_filtered_bed    //    path: *.include_regions.bed
    censat_blacklist_report = ch_censat_blacklist_report // path: censat_blacklist.report.tsv (--censat_blacklist_classes)
    bwa_index     = ch_bwa_index              //    path: bwa/index/
    bowtie2_index = ch_bowtie2_index          //    path: bowtie2/index/
    chromap_index = ch_chromap_index          //    path: genome.index
    star_index    = ch_star_index             //    path: star/index/
    versions    = ch_versions.ifEmpty(null)   // channel: [ versions.yml ]
}
