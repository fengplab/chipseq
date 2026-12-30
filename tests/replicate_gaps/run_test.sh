#!/bin/bash
# Test: samplesheets split by control, with replicate numbers that have gaps (one run per input library, as
# run_chipseq_slurm.sh writes them). Runs the pipeline's INPUT_CHECK and its IP/control pairing and consensus
# grouping (see main.nf) on synthetic, empty FASTQs. Needs nextflow 25.10.2 and python on PATH.
# Usage: run_test.sh [NEXTFLOW]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
NXF=${1:-nextflow}
OUT=$HERE/../out/replicate_gaps
mkdir -p "$OUT"
cd "$OUT"
find . -mindepth 1 -maxdepth 1 -exec rm -rf {} +
fail() { echo "FAIL: $*" >&2; exit 1; }
pass() { echo "ok: $*"; }

echo "== 0. The harness's copies of the pipeline's channel code still match the pipeline"
python3 - "$HERE/main.nf" "$HERE/../../workflows/chipseq.nf" \
    "$HERE/../../subworkflows/local/bed_consensus_quantify_qc_bedtools_featurecounts_deseq2.nf" <<'PY'
import re, sys
norm = lambda s: re.sub(r"\s+", " ", s).strip()
harness, wf, cons = (norm(open(p).read()) for p in sys.argv[1:])
blocks = {
    wf: [
        "meta_clone.remove('read_group') meta_clone.id = meta_clone.id - ~/_T\\d+$/ [ meta_clone, bam ] } .groupTuple(by: [0])",
        "meta.control ? null : [ meta.id, [ bam ] , [ bai ] ]",
        "meta.control ? [ meta.control, meta, [ bam ], [ bai ] ] : null } .combine(ch_control_bam_bai, by: 0) .map { it -> [ it[1] , it[2] + it[4], it[3] + it[5] ] }",
    ],
    cons: [
        "[ meta.antibody, meta.id - ~/_REP\\d+$/, peak ] } .groupTuple()",
        "meta_new.replicates_exist = groups.max { it.value }.value > 1",
    ],
}
for src, bl in blocks.items():
    for b in bl:
        if b not in src: sys.exit("pipeline code changed, update main.nf: " + b)
        if b not in harness: sys.exit("harness lacks: " + b)
PY
pass "channel code matches workflows/chipseq.nf and the consensus subworkflow"

mkdir fq
for f in ipr1 ipr2 ipr3a ipr3b ipr4 in1 in2; do for r in 1 2; do : | gzip > "fq/${f}_R${r}.fastq.gz"; done; done
P=$OUT/fq
row() { echo "$1,$P/$2_R1.fastq.gz,$P/$2_R2.fastq.gz,$3,$4,$5,$6"; }
H=sample,fastq_1,fastq_2,replicate,antibody,control,control_replicate
# batch for input replicate 1: IP replicates 1 and 3 (replicate 3 sequenced twice)
{ echo $H; row IPX ipr1 1 FLAG INX 1; row IPX ipr3a 3 FLAG INX 1; row IPX ipr3b 3 FLAG INX 1; row INX in1 1 "" "" ""; } > gaps13.csv
# batch for input replicate 2: IP replicates 2 and 4, input replicate 2 only
{ echo $H; row IPX ipr2 2 FLAG INX 2; row IPX ipr4 4 FLAG INX 2; row INX in2 2 "" "" ""; } > gaps24.csv
# everything in one sheet (consecutive numbers: worked before the change too)
{ echo $H; row IPX ipr1 1 FLAG INX 1; row IPX ipr2 2 FLAG INX 2; row IPX ipr3a 3 FLAG INX 1; row IPX ipr3b 3 FLAG INX 1
  row IPX ipr4 4 FLAG INX 2; row INX in1 1 "" "" ""; row INX in2 2 "" "" ""; } > all.csv
{ echo $H; row IPX ipr1 0 FLAG INX 1; row INX in1 1 "" "" ""; } > rep0.csv
{ echo $H; row IPX ipr1 1 FLAG INX 2; row INX in1 1 "" "" ""; } > missing_ctl.csv

run() { "$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --input "$1" --outdir "res_$2" -ansi-log false \
        > "nf_$2.log" 2>&1; }
expect() {  # name file expected-content
    diff <(printf '%s\n' "$3") "res_$1/$2" > /dev/null || { echo "--- expected"; printf '%s\n' "$3"; echo "--- got"; cat "res_$1/$2"; fail "$1 $2"; }
}

echo "== 1. Input replicate 1 batch: IP replicates 1 and 3; replicate 3's two runs merge into IPX_REP3"
run gaps13.csv gaps13 || { tail -20 nf_gaps13.log; fail "gaps13 run"; }
expect gaps13 libraries.tsv "$(printf 'INX_REP1\t\tin1_R1.fastq.gz\nIPX_REP1\tINX_REP1\tipr1_R1.fastq.gz\nIPX_REP3\tINX_REP1\tipr3a_R1.fastq.gz')"
expect gaps13 pairs.tsv "$(printf 'IPX_REP1\tINX_REP1\tipr1_R1.fastq.gz,in1_R1.fastq.gz\nIPX_REP3\tINX_REP1\tipr3a_R1.fastq.gz,in1_R1.fastq.gz')"
expect gaps13 consensus.tsv "$(printf 'FLAG\tmultiple_groups=false\treplicates_exist=true\tn=2')"
grep -q 'IPX_REP3_T2' res_gaps13/pipeline_info/samplesheet.valid.csv || fail "second run of replicate 3 not kept as IPX_REP3_T2"
pass "IPX_REP1 and IPX_REP3 both paired with INX_REP1; replicate numbers kept; consensus sees 2 replicates"

echo "== 2. Input replicate 2 batch: IP replicates 2 and 4, no replicate 1 anywhere in the sheet"
run gaps24.csv gaps24 || { tail -20 nf_gaps24.log; fail "gaps24 run"; }
expect gaps24 pairs.tsv "$(printf 'IPX_REP2\tINX_REP2\tipr2_R1.fastq.gz,in2_R1.fastq.gz\nIPX_REP4\tINX_REP2\tipr4_R1.fastq.gz,in2_R1.fastq.gz')"
pass "IPX_REP2 and IPX_REP4 paired with INX_REP2"

echo "== 3. All in one sheet (regression: consecutive numbers)"
run all.csv all || { tail -20 nf_all.log; fail "all run"; }
expect all pairs.tsv "$(printf 'IPX_REP1\tINX_REP1\tipr1_R1.fastq.gz,in1_R1.fastq.gz\nIPX_REP2\tINX_REP2\tipr2_R1.fastq.gz,in2_R1.fastq.gz\nIPX_REP3\tINX_REP1\tipr3a_R1.fastq.gz,in1_R1.fastq.gz\nIPX_REP4\tINX_REP2\tipr4_R1.fastq.gz,in2_R1.fastq.gz')"
pass "4 IP replicates, each with its input replicate"

echo "== 4. Still rejected: replicate 0, and a control replicate that is not in the sheet"
if run rep0.csv rep0; then fail "replicate 0 accepted"; fi
grep -q 'Replicate ids must be integers >= 1!' nf_rep0.log || { tail -20 nf_rep0.log; fail "replicate 0: wrong error"; }
if run missing_ctl.csv missing_ctl; then fail "missing control replicate accepted"; fi
grep -q 'Control identifier and replicate has to match' nf_missing_ctl.log || { tail -20 nf_missing_ctl.log; fail "missing control: wrong error"; }
pass "both rejected with the checker's messages"
echo "ALL PASSED"
