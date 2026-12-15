/*
 * Blacklist from CenSat classes (--censat_blacklist_classes), combined (union) with --blacklist when given.
 *
 * censat : BED8 from BIGBED_TO_BED / FEATURES_TO_BED (chrom start end name score strand class family), already on
 *          this genome's chromosome names; the class is column 7.
 * classes: comma-separated class names, case-insensitive; 'name' matches the class exactly, 'name*' matches every
 *          class starting with 'name'. Every entry must match at least one class, otherwise the task fails and
 *          lists the classes present.
 * pad    : bp added on each side of every selected feature (clipped to the chromosome; bedtools slop).
 * All files are BED (0-based half-open); no coordinate conversion is applied.
 */
process CENSAT_BLACKLIST {
    tag "censat"
    label 'process_single'

    conda "bioconda::bedtools=2.30.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bedtools:2.30.0--hc088bd4_0':
        'biocontainers/bedtools:2.30.0--hc088bd4_0' }"

    input:
    tuple val(meta), path(censat)
    path  sizes
    path  blacklist   // --blacklist (after renaming), or [] if none
    val   classes
    val   pad

    output:
    path "blacklist.censat_combined.bed", emit: bed
    path "censat_blacklist.bed"         , emit: censat_bed
    path "censat_blacklist.report.tsv"  , emit: report
    path "censat_classes.tsv"           , emit: classes
    path "versions.yml"                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def bl = blacklist ? "$blacklist" : ''
    """
    set -euo pipefail
    case "${pad}" in ''|*[!0-9]*) echo "ERROR: censat_blacklist_pad must be a whole number of bp, got '${pad}'" >&2; exit 1 ;; esac

    awk -F'\\t' 'NF < 7 { print "ERROR: ${censat} line " NR " has " NF " columns; the CenSat class is read from column 7" > "/dev/stderr"; exit 1 }' $censat
    [ -s $censat ] || { echo "ERROR: no CenSat features on this genome's chromosomes (see the CenSat chrom_report.tsv)" >&2; exit 1; }

    # Every class with its feature count and bp (BED lengths, before merging)
    awk -F'\\t' -v OFS='\\t' '{ n[\$7]++; bp[\$7] += \$3 - \$2 } END { for (c in n) print c, n[c], bp[c] }' $censat \\
        | LC_ALL=C sort -k1,1 > classes.tmp
    { printf "censat_class\\tfeatures\\tbp\\n"; cat classes.tmp; } > censat_classes.tsv

    # Select the classes named in --censat_blacklist_classes ('name' exact, 'name*' prefix; case-insensitive)
    awk -F'\\t' -v OFS='\\t' -v pats="${classes}" '
        BEGIN {
            np = split(pats, P, ",")
            for (i = 1; i <= np; i++) { p = P[i]; gsub(/^[[:space:]]+|[[:space:]]+\$/, "", p); if (p != "") { k++; pat[k] = tolower(p) } }
        }
        FNR == NR {
            lc = tolower(\$1)
            for (i = 1; i <= k; i++) {
                p = pat[i]
                if (substr(p, length(p)) == "*") { pre = substr(p, 1, length(p) - 1); hit = (pre != "" && substr(lc, 1, length(pre)) == pre) }
                else hit = (lc == p)
                if (hit) { keep[\$1] = 1; used[i] = 1 }
            }
            next
        }
        (\$7 in keep) { print \$1, \$2, \$3, \$7 }
        END {
            for (c in keep) print c > "selected_classes.txt"
            if (k == 0) print "(no class names given)" > "unmatched.txt"
            for (i = 1; i <= k; i++) if (!used[i]) print pat[i] > "unmatched.txt"
        }' classes.tmp $censat > selected.bed
    if [ -s unmatched.txt ]; then
        echo "ERROR: these censat_blacklist_classes entries match no CenSat class: \$(tr '\\n' ' ' < unmatched.txt)" >&2
        echo "       Classes in this CenSat file: \$(cut -f1 classes.tmp | tr '\\n' ' ')" >&2
        echo "       Use exact names, or 'name*' for every class starting with 'name' (case-insensitive)." >&2
        exit 1
    fi
    [ -s selected.bed ] || { echo "ERROR: no CenSat features selected" >&2; exit 1; }

    # Pad (clipped to the chromosome), sort, merge; column 4 lists the classes in each merged interval
    if [ "${pad}" -gt 0 ]; then
        bedtools slop -i selected.bed -g $sizes -b ${pad} > selected.padded.bed
    else
        cp selected.bed selected.padded.bed
    fi
    LC_ALL=C sort -k1,1 -k2,2n selected.padded.bed | bedtools merge -i stdin -c 4 -o distinct > censat_blacklist.bed

    # Union with --blacklist (BED3), merged
    : > user_blacklist.bed
    if [ -n "${bl}" ]; then
        awk -F'\\t' -v OFS='\\t' '!/^(#|track|browser)/ && NF >= 3 { print \$1, \$2, \$3 }' ${bl} | LC_ALL=C sort -k1,1 -k2,2n \\
            | bedtools merge -i stdin > user_blacklist.bed
    fi
    cut -f1-3 censat_blacklist.bed | cat - user_blacklist.bed | LC_ALL=C sort -k1,1 -k2,2n \\
        | bedtools merge -i stdin > blacklist.censat_combined.bed.tmp

    sum_bp() { awk '{ s += \$3 - \$2 } END { print s + 0 }' "\$1"; }
    censat_bp=\$(sum_bp censat_blacklist.bed)
    user_bp=\$(sum_bp user_blacklist.bed)
    final_bp=\$(sum_bp blacklist.censat_combined.bed.tmp)
    if [ -s user_blacklist.bed ]; then
        overlap_bp=\$(cut -f1-3 censat_blacklist.bed | bedtools intersect -a stdin -b user_blacklist.bed | awk '{ s += \$3 - \$2 } END { print s + 0 }')
    else
        overlap_bp=0
    fi
    [ \$(( censat_bp + user_bp - overlap_bp )) -eq "\$final_bp" ] || { echo "ERROR: blacklist sizes do not add up (\$censat_bp + \$user_bp - \$overlap_bp != \$final_bp)" >&2; exit 1; }

    {
        printf "section\\tname\\tfeatures\\tbp\\n"
        LC_ALL=C sort selected_classes.txt | while read -r c; do
            awk -F'\\t' -v OFS='\\t' -v c="\$c" '\$1 == c { print "selected_class", \$1, \$2, \$3 }' classes.tmp
        done
        printf "settings\\tclasses_requested\\t\\t%s\\n" "${classes}"
        printf "settings\\tpad_bp\\t\\t%s\\n" "${pad}"
        printf "total\\tcensat_blacklist_merged\\t%s\\t%s\\n" "\$(wc -l < censat_blacklist.bed | tr -d ' ')" "\$censat_bp"
        printf "total\\tblacklist_file_merged\\t%s\\t%s\\n" "\$(wc -l < user_blacklist.bed | tr -d ' ')" "\$user_bp"
        printf "total\\toverlap_censat_and_blacklist_file\\t\\t%s\\n" "\$overlap_bp"
        printf "total\\tcombined_blacklist\\t%s\\t%s\\n" "\$(wc -l < blacklist.censat_combined.bed.tmp | tr -d ' ')" "\$final_bp"
    } > censat_blacklist.report.tsv
    mv blacklist.censat_combined.bed.tmp blacklist.censat_combined.bed
    echo "CenSat blacklist: \$(LC_ALL=C sort selected_classes.txt | tr '\\n' ' ')-> \$censat_bp bp; combined blacklist \$final_bp bp" >&2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed -e "s/bedtools v//g")
    END_VERSIONS
    """

    stub:
    """
    touch blacklist.censat_combined.bed censat_blacklist.bed censat_blacklist.report.tsv censat_classes.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: 2.30.0
    END_VERSIONS
    """
}
