#!/bin/bash
#SBATCH --job-name=bowtie2_index_t2t_virus
#SBATCH --partition defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=logs/build_bowtie2_index_%j.out
#SBATCH --error=logs/build_bowtie2_index_%j.out
# ==============================================================================
# Build, ONCE, the Bowtie2 index that nf-core/chipseq (this modified version) would build itself, so every batch can
# reuse it with --bowtie2_index. It reproduces the pipeline's reference steps exactly, with the pipeline's own scripts
# and containers:
#   1. rename the host FASTA, GTF and blacklist with the chromosome alias table   (bin/rename_chroms.py, like --chrom_alias)
#   2. append the viral panel to the renamed host FASTA                          (bin/combine_viral_genome.py, like --viral_fasta)
#   3. bowtie2-build the combined genome                                          (same Bowtie2 2.5.2 container)
#   4. check that the index contains exactly the combined genome's sequence names (what the pipeline checks too)
# The pipeline finds the index by its *.rev.1.bt2 file, so the index file names do not matter; the SEQUENCE names
# inside it do, which is why the index must be built from the renamed + viral FASTA.
#
# Submit from the launch directory:   mkdir -p logs && sbatch build_bowtie2_index.sh
# At the end it prints the settings to put in nextflow-params.yml and run_chipseq_slurm.sh.
# ==============================================================================
set -euo pipefail

# ---- settings ---------------------------------------------------------------------
REF=/home/bradlem9/isilon/cGAS/motif_analysis/data/ref/Human-T2T
HOST_FASTA=$REF/GCA_009914755.4_T2T-CHM13v2.0_genomic.fna          # GenBank T2T (includes chrM)
GTF=$REF/GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf                  # RefSeq GTF (same coordinates)
ALIAS=$REF/hs1.chromAlias.txt
ALIAS_COLUMN=ucsc
BLACKLIST=$REF/hs1_rDNA_blacklist.bed                                # optional: set to "" if none
VIRAL_FASTA=/home/bradlem9/isilon/cGAS/motif_analysis/data/ref/viruses/virus_panel.fa   # set to "" for host only
OUTDIR=$REF/prepared_t2t_chr                                         # everything is written here
PIPELINE=/home/bradlem9/bradlem9/chipseq/chipseq                     # local pipeline checkout (for its bin/ scripts)
CACHE=/home/bradlem9/bradlem9/chipseq/cache                          # Singularity image cache (prefetched)
THREADS=${SLURM_CPUS_PER_TASK:-8}
# -------------------------------------------------------------------------------------

PY_IMG=$CACHE/depot.galaxyproject.org-singularity-python-3.8.3.img
BT2_IMG=$CACHE/depot.galaxyproject.org-singularity-bowtie2-2.5.2--py39h6fed5c7_0.img

# Container tools: clear host language library paths (they can break the container's Perl/Python) and load Singularity
unset PERL5LIB PERLLIB PYTHONPATH PYTHONHOME PYTHONUSERBASE R_LIBS R_LIBS_USER || true
if ! type module >/dev/null 2>&1; then
    for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [ -f "$f" ] && source "$f" && break; done
fi
module load singularity

# Real paths (this cluster uses symlinked paths, which containers do not see) and the folders to bind into containers
real() { readlink -f "$1"; }
for v in HOST_FASTA GTF ALIAS PIPELINE PY_IMG BT2_IMG; do
    p="${!v}"; [ -e "$p" ] || { echo "ERROR: $v not found: $p" >&2; exit 1; }
    printf -v "$v" '%s' "$(real "$p")"
done
[ -z "$VIRAL_FASTA" ] || { [ -e "$VIRAL_FASTA" ] || { echo "ERROR: VIRAL_FASTA not found: $VIRAL_FASTA" >&2; exit 1; }; VIRAL_FASTA=$(real "$VIRAL_FASTA"); }
[ -z "$BLACKLIST" ]   || { [ -e "$BLACKLIST" ]   || { echo "ERROR: BLACKLIST not found: $BLACKLIST" >&2; exit 1; }; BLACKLIST=$(real "$BLACKLIST"); }
mkdir -p "$OUTDIR"; OUTDIR=$(real "$OUTDIR")
BINDS=$(for p in "$HOST_FASTA" "$GTF" "$ALIAS" "$PIPELINE/bin" "$OUTDIR" ${VIRAL_FASTA:+"$VIRAL_FASTA"} ${BLACKLIST:+"$BLACKLIST"}; do
            [ -d "$p" ] && echo "$p" || dirname "$p"; done | sort -u | paste -sd, -)
py()  { singularity exec -B "$BINDS" "$PY_IMG"  "$@"; }
bt2() { singularity exec -B "$BINDS" "$BT2_IMG" "$@"; }
strip_ext() { local b; b=$(basename "$1"); b=${b%.gz}; b=${b%.fa}; b=${b%.fasta}; b=${b%.fna}; echo "$b"; }

echo "Building on $(hostname) with $THREADS threads ($(date))"
echo "  output: $OUTDIR"
cd "$OUTDIR"

# ---- 1. rename (same script and options as the pipeline's --chrom_alias step) ---------------
HOST_NAME=$(strip_ext "$HOST_FASTA")
RENAMED_FASTA=$OUTDIR/$(basename "${HOST_FASTA%.gz}")
RENAMED_GTF=$OUTDIR/$(basename "${GTF%.gz}")
echo "== 1. Renaming chromosomes with $(basename "$ALIAS") (column '$ALIAS_COLUMN')"
py python3 "$PIPELINE/bin/rename_chroms.py" --format fasta --column "$ALIAS_COLUMN" --report "$OUTDIR/rename_fasta.tsv" "$HOST_FASTA" "$ALIAS" "$RENAMED_FASTA"
py python3 "$PIPELINE/bin/rename_chroms.py" --format tab   --column "$ALIAS_COLUMN" --report "$OUTDIR/rename_gtf.tsv"   "$GTF" "$ALIAS" "$RENAMED_GTF"
if [ -n "$BLACKLIST" ]; then
    RENAMED_BL=$OUTDIR/$(basename "${BLACKLIST%.gz}")
    py python3 "$PIPELINE/bin/rename_chroms.py" --format tab --column "$ALIAS_COLUMN" --allow_none --report "$OUTDIR/rename_blacklist.tsv" "$BLACKLIST" "$ALIAS" "$RENAMED_BL"
fi
grep '>' "$RENAMED_FASTA" | sed 's/^>//; s/ .*//' | tr '\n' ' '; echo

# ---- 2. add the viral panel (same script as the pipeline's --viral_fasta step) -------------------
if [ -n "$VIRAL_FASTA" ]; then
    COMBINED=$OUTDIR/${HOST_NAME}.with_$(strip_ext "$VIRAL_FASTA").fa
    echo "== 2. Adding viral genomes from $(basename "$VIRAL_FASTA")"
    py python3 "$PIPELINE/bin/combine_viral_genome.py" --host "$RENAMED_FASTA" --viral "$VIRAL_FASTA" --out "$COMBINED" --contigs "$OUTDIR/viral_contigs.tsv"
else
    COMBINED=$RENAMED_FASTA
    echo "== 2. No viral panel: indexing the renamed host genome"
fi

# ---- 3. build -----------------------------------------------------------------------------------------
INDEX_DIR=$OUTDIR/bowtie2
INDEX=$INDEX_DIR/$(strip_ext "$COMBINED")
rm -rf "$INDEX_DIR.tmp" && mkdir -p "$INDEX_DIR.tmp"
echo "== 3. bowtie2-build ($(date))"
bt2 bowtie2-build --threads "$THREADS" "$COMBINED" "$INDEX_DIR.tmp/$(basename "$INDEX")" > "$OUTDIR/bowtie2_build.log" 2>&1 \
    || { echo "ERROR: bowtie2-build failed; last lines of $OUTDIR/bowtie2_build.log:" >&2; tail -20 "$OUTDIR/bowtie2_build.log" >&2; exit 1; }
rm -rf "$INDEX_DIR" && mv "$INDEX_DIR.tmp" "$INDEX_DIR"      # only a complete index ever appears under bowtie2/
echo "   done ($(date))"

# ---- 4. check: index names == combined genome names (what the pipeline checks before aligning) ------------
echo "== 4. Checking the index"
bt2 bowtie2-inspect -n "$INDEX" | awk '{print $1}' | sort > "$OUTDIR/index_names.txt"
grep '>' "$COMBINED" | sed 's/^>//; s/[[:space:]].*//' | sort > "$OUTDIR/genome_names.txt"
if ! cmp -s "$OUTDIR/index_names.txt" "$OUTDIR/genome_names.txt"; then
    echo "ERROR: index and genome sequence names differ:" >&2
    diff "$OUTDIR/index_names.txt" "$OUTDIR/genome_names.txt" | head -20 >&2
    exit 1
fi
echo "   OK: $(wc -l < "$OUTDIR/index_names.txt") sequences, e.g. $(head -3 "$OUTDIR/index_names.txt" | paste -sd' ' -) ..."
grep -qx chrM "$OUTDIR/index_names.txt" && echo "   chrM present" || echo "   WARNING: no chrM in the index"
if [ -n "$VIRAL_FASTA" ]; then
    # Every viral sequence must be in the index (and so in the combined FASTA it was built from)
    n_viral=$(cut -f1 "$OUTDIR/viral_contigs.tsv" | sed '/^$/d' | wc -l)
    [ "$n_viral" -gt 0 ] || { echo "ERROR: no viral sequences listed in $OUTDIR/viral_contigs.tsv" >&2; exit 1; }
    missing=$(awk -F'\t' 'NR == FNR { h[$1] = 1; next } $1 != "" && !($1 in h) { printf "%s ", $1 }' "$OUTDIR/index_names.txt" "$OUTDIR/viral_contigs.tsv")
    [ -z "$missing" ] || { echo "ERROR: viral sequence(s) missing from the index: $missing" >&2; exit 1; }
    echo "   OK: all $n_viral viral sequence(s) in the index: $(cut -f1 "$OUTDIR/viral_contigs.tsv" | paste -sd' ' -)"
fi
rm -f "$OUTDIR/index_names.txt" "$OUTDIR/genome_names.txt"
# The combined FASTA is kept: it is the exact sequence the index was built from (host + viral), for later analyses.
# The pipeline itself does not need it: it is given the renamed host FASTA plus --viral_fasta and recombines them.

cat <<EOF

=====================================================================================
Index ready: $INDEX_DIR
Genome the index was built from (host${VIRAL_FASTA:+ + viral}): $COMBINED
Renamed host-only FASTA (use as GENOME= below): $RENAMED_FASTA
Use it in every run (the pipeline then skips renaming and index building):

  nextflow-params.yml:
      bowtie2_index: '$INDEX_DIR'
      viral_fasta: '${VIRAL_FASTA:-<not used>}'
${BLACKLIST:+      blacklist: '$RENAMED_BL'
}      # remove (or comment out) the chrom_alias line: the files below are already renamed

  run_chipseq_slurm.sh (Human section):
      GENOME='$RENAMED_FASTA'
      GTF='$RENAMED_GTF'

Then run:  sbatch preflight_reference.py   (checks names, index contents and everything else)
=====================================================================================
EOF
