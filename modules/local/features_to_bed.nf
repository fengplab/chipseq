/*
 * Convert a RepeatMasker (.out / UCSC rmsk.txt) or CenSat (BED) annotation to a sorted BED6+2 file
 */
process FEATURES_TO_BED {
    tag "$meta.id"
    label 'process_medium'

    conda "conda-forge::python=3.8.3"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.8.3' :
        'biocontainers/python:3.8.3' }"

    input:
    tuple val(meta), path(annotation)
    path  sizes
    path  alias   // optional chromosome alias table ([] if none)
    path  class_map // CenSat raw_class -> primary_class TSV ([] if none); used only for meta.id 'censat'
    path  secondary_rules // CenSat secondary-class rules TSV ([] if none); used only for meta.id 'censat'

    output:
    tuple val(meta), path("*.prepared.bed")    , emit: bed
    tuple val(meta), path("*.chrom_report.tsv"), emit: report
    tuple val(meta), path("*.censat_{classification.txt,secondary.tsv}"), emit: classification, optional: true
    path "versions.yml"           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script: // This script is bundled with the pipeline, in nf-core/chipseq/bin/
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ("${annotation}" == "${prefix}.prepared.bed") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    features_to_bed.py \\
        $annotation \\
        $sizes \\
        ${prefix}.prepared.bed \\
        --type ${meta.id} \\
        --report ${prefix}.source.chrom_report.tsv \\
        ${alias ? "--alias ${alias}" : ''} \\
        ${meta.id == 'censat' && class_map ? "--class-map ${class_map}" : ''} \\
        ${meta.id == 'censat' && secondary_rules ? "--secondary-rules ${secondary_rules}" : ''} \\
        ${meta.id == 'censat' ? "--class-report ${prefix}" : ''} \\
        ${params.chrom_names_strict ? '' : '--allow_none'} \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def censat = meta.id == 'censat' ? "touch ${prefix}.censat_classification.txt ${prefix}.censat_secondary.tsv" : ''
    """
    printf 'chr1\\t0\\t1\\tstub\\t0\\t.\\tstub\\tNA\\n' > ${prefix}.prepared.bed
    touch ${prefix}.source.chrom_report.tsv
    ${censat}
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
