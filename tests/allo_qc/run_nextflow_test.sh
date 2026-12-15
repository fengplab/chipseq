#!/bin/bash
# Runs the Allo QC subworkflow through Nextflow on the two-run fixture and checks it gives the same tables as
# run_test.sh (one run). Needs: nextflow (25.10.2), python3 + pysam + numpy, bedtools. Usage: run_nextflow_test.sh [NEXTFLOW]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
NXF=${1:-nextflow}
OUT=$HERE/../out/allo_qc_nf
rm -rf "$OUT"; mkdir -p "$OUT"
bash "$HERE/run_test.sh" "$OUT/direct" > "$OUT/direct.log" 2>&1 || { tail -20 "$OUT/direct.log"; exit 1; }
mkdir -p "$OUT/fix2"
python3 "$HERE/split_runs.py" "$OUT/direct/fix" "$OUT/fix2"
cp "$OUT/direct/fix/censat.bed" "$OUT/fix2/"
cd "$OUT"
"$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --fixture "$OUT/fix2" --outdir "$OUT/results" -ansi-log false > nf.log 2>&1 \
    || { tail -40 nf.log; echo "FAIL: nextflow run" >&2; exit 1; }
Q=$OUT/results/bowtie2/library/allo/qc
cmp "$Q/S1_REP1.allo_qc.censat.tsv" "$OUT/direct/S1_REP1.allo_qc.censat.tsv" || { echo "FAIL: two-run tables differ from one-run tables" >&2; exit 1; }
cmp "$Q/S1_REP1.allo_qc.score_gaps.tsv" "$OUT/direct/S1_REP1.allo_qc.score_gaps.tsv" || { echo "FAIL: score gaps differ" >&2; exit 1; }
[ "$(wc -l < "$Q/allo_qc_censat_mqc.tsv")" -gt 0 ] || { echo "FAIL: no MultiQC table" >&2; exit 1; }
echo "PASS: two sequencing runs grouped into one library give the same tables as one run"
"$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --fixture "$OUT/fix2" --outdir "$OUT/stub" -stub-run -ansi-log false > stub.log 2>&1 \
    || { tail -40 stub.log; echo "FAIL: -stub-run" >&2; exit 1; }
echo "PASS: -stub-run"
