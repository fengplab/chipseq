#!/bin/bash
# Test: with --macs_gsize unset, the khmer genome size must reach MACS3 as a value channel, so every IP in a run
# gets its own MACS3 task (3 IPs sharing one input -> 3 tasks), with and without a blacklist.
# Usage: run_test.sh [NEXTFLOW]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
NXF=${1:-nextflow}
OUT=$HERE/../out/macs3_gsize
mkdir -p "$OUT"
cd "$OUT"
find . -mindepth 1 -maxdepth 1 -exec rm -rf {} +
fail() { echo "FAIL: $*" >&2; exit 1; }

echo "== 0. The harness's copy of the genome-size block matches workflows/chipseq.nf"
python3 - "$HERE/main.nf" "$HERE/../../workflows/chipseq.nf" <<'PY'
import re, sys
norm = lambda s: re.sub(r"\s+", " ", s).strip()
def block(text):
    i = text.index("ch_macs_gsize = params.macs_gsize")
    j = text.index("ch_macs_gsize = KHMER_UNIQUEKMERS.out.kmers", i)
    return norm(text[i:text.index("\n", j)])
h, w = (block(open(p).read()) for p in sys.argv[1:])
if h != w:
    sys.exit("genome-size block differs between the harness and workflows/chipseq.nf:\n harness: %s\n workflow: %s" % (h, w))
PY
echo "ok"

expect3() {  # name, extra args
    local name=$1; shift
    "$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" -stub-run -ansi-log false --outdir "res_$name" "$@" \
        > "nf_$name.log" 2>&1 || { tail -20 "nf_$name.log"; fail "$name: run failed"; }
    local got; got=$(tr '\n' ' ' < "res_$name/macs3_tasks.txt")
    [ "$got" = "IPX_REP1 IPX_REP2 IPX_REP3 " ] || fail "$name: MACS3 ran for [$got], expected IPX_REP1 IPX_REP2 IPX_REP3"
    echo "ok: $name -> MACS3 ran for $got"
}
echo "== 1. Blacklist set (include-regions BED is a queue channel)"
expect3 blacklist --blacklist "$HERE/fixture/include_regions.bed"
echo "== 2. No blacklist"
expect3 no_blacklist
echo "== 3. --macs_gsize given"
expect3 gsize_given --macs_gsize 1000000
echo "ALL PASSED"
