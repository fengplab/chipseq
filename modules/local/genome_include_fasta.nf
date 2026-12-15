/*
 * Host genome sequence inside the include regions (genome minus the blacklist, viral contigs and --exclude_contigs),
 * one FASTA record per region, for the effective genome size (KHMER_UNIQUEKMERS). Separate records keep k-mers
 * from spanning a removed region. Include regions are BED (0-based half-open), read as such by bedtools getfasta.
 */
process GENOME_INCLUDE_FASTA {
    tag "$fasta"
    label 'process_single'

    conda "bioconda::bedtools=2.30.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bedtools:2.30.0--hc088bd4_0':
        'biocontainers/bedtools:2.30.0--hc088bd4_0' }"

    input:
    path fasta     // host genome (no viral contigs)
    path include_bed   // *.include_regions.bed from GENOME_BLACKLIST_REGIONS

    output:
    path "include_regions.fa"        , emit: fasta
    path "include_regions.bp.tsv"    , emit: report
    path "versions.yml"              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    set -euo pipefail
    # Keep include regions on host sequences only (viral contigs are excluded upstream; this is a second guard)
    grep '^>' $fasta | sed 's/^>//; s/[[:space:]].*//' > host_names.txt
    awk -F'\\t' -v OFS='\\t' 'FNR == NR { h[\$1] = 1; next } (\$1 in h) && \$3 > \$2 { print \$1, \$2, \$3 }' host_names.txt $include_bed > regions.bed
    [ -s regions.bed ] || { echo "ERROR: no include region lies on a host sequence of $fasta" >&2; exit 1; }

    bedtools getfasta -fi $fasta -bed regions.bed -fo include_regions.fa.tmp
    n_rec=\$(grep -c '^>' include_regions.fa.tmp)
    n_reg=\$(wc -l < regions.bed | tr -d ' ')
    [ "\$n_rec" -eq "\$n_reg" ] || { echo "ERROR: \$n_reg include regions but \$n_rec FASTA records" >&2; exit 1; }
    mv include_regions.fa.tmp include_regions.fa

    host_bp=\$(awk '!/^>/ { s += length(\$0) } END { print s + 0 }' $fasta)
    incl_bp=\$(awk -F'\\t' '{ s += \$3 - \$2 } END { print s + 0 }' regions.bed)
    printf "metric\\tbp\\nhost_genome\\t%s\\ninclude_regions\\t%s\\nremoved\\t%s\\n" "\$host_bp" "\$incl_bp" "\$(( host_bp - incl_bp ))" > include_regions.bp.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed -e "s/bedtools v//g")
    END_VERSIONS
    """

    stub:
    """
    touch include_regions.fa include_regions.bp.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: 2.30.0
    END_VERSIONS
    """
}
