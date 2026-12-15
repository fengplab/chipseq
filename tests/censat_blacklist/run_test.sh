#!/bin/bash
# Test of the CenSat blacklist and the include-region FASTA used for the effective genome size.
# Needs: nextflow (25.10.2), python3, bedtools on PATH. Usage: bash tests/censat_blacklist/run_test.sh [NEXTFLOW]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
NXF=${1:-nextflow}
OUT=$HERE/../out/censat_blacklist
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
fail() { echo "FAIL: $*" >&2; exit 1; }
python3 "$HERE/make_fixture.py" fix
run() { local name=$1; shift
    "$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --fixture "$OUT/fix" --outdir "$OUT/$name" -ansi-log false "$@" > "$name.log" 2>&1; }
val() { awk -F'\t' -v s="$2" -v n="$3" '$1 == s && $2 == n { print $4 }' "$1"; }
bp()  { awk '{ s += $3 - $2 } END { print s + 0 }' "$1"; }

echo "== 1. classes 'rDNA,HSAT*' + blacklist file, pad 0"
run t1 || { tail -30 t1.log; fail "run 1"; }
R=t1/censat_blacklist.report.tsv
[ "$(val $R total censat_blacklist_merged)" = 4500 ] || fail "CenSat bp $(val $R total censat_blacklist_merged), want 4500"
[ "$(val $R total blacklist_file_merged)" = 1600 ]   || fail "blacklist file bp, want 1600"
[ "$(val $R total overlap_censat_and_blacklist_file)" = 500 ] || fail "overlap, want 500"
[ "$(val $R total combined_blacklist)" = 5600 ]      || fail "combined bp, want 5600"
[ "$(bp t1/blacklist.censat_combined.bed)" = 5600 ]  || fail "combined BED bp"
[ "$(awk -F'\t' '$1 == "selected_class" { print $2 }' $R | tr '\n' ' ')" = "hsat1A hsat2 hsat3 rDNA " ] || fail "selected classes: $(awk -F'\t' '$1 == "selected_class" { print $2 }' $R | tr '\n' ' ')"
grep -q "^chrA	1000	4000	hsat2,rDNA$" t1/censat_blacklist.bed || fail "touching rDNA + hsat2 not merged into one interval"
[ "$(wc -l < t1/censat_classes.tsv)" = 7 ] || fail "class list should have 6 classes + header"
B=t1/include_regions.bp.tsv
[ "$(awk -F'\t' '$1 == "include_regions" { print $2 }' $B)" = 24400 ] || fail "include regions bp $(cat $B)"
[ "$(awk -F'\t' '$1 == "host_genome" { print $2 }' $B)" = 31000 ] || fail "host bp"
python3 - <<'P' || fail "include FASTA sequence differs from the expected regions"
def read(p):
    d, n = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): n = l[1:]; d[n] = ""
        else: d[n] += l
    return d
a, b = read("t1/include_regions.fa"), read("fix/expected_include.fa")
assert a == b, (sorted(a), sorted(b))
P
echo "   CenSat 4,500 bp + file 1,600 - overlap 500 = 5,600 bp; include regions 24,400 bp in 5 records with the right sequence: ok"

echo "== 2. pad 100 (clipped at chromosome end), no blacklist file"
run t2 --censat_blacklist_pad 100 --with_blacklist false || { tail -30 t2.log; fail "run 2"; }
[ "$(val t2/censat_blacklist.report.tsv total censat_blacklist_merged)" = 5000 ] || fail "padded bp, want 5000"
grep -q "^chrB	9400	10000	hsat1A$" t2/censat_blacklist.bed || fail "padding not clipped at chrB end"
[ "$(val t2/censat_blacklist.report.tsv total combined_blacklist)" = 5000 ] || fail "combined without file"
echo "   ok"

echo "== 3. a class name that matches nothing stops the run"
if run t3 --censat_blacklist_classes 'rDNA,hsat9'; then fail "run 3 should fail"; fi
grep -q "match no CenSat class: hsat9" t3.log || { tail -20 t3.log; fail "no clear error for hsat9"; }
grep -q "Classes in this CenSat file: active_hor ct hsat1A hsat2 hsat3 rDNA" t3.log || fail "class list not shown"
[ ! -e t3/blacklist.censat_combined.bed ] || fail "output published by a failed run"
echo "   ok: $(grep -m1 'class: hsat9' t3.log | sed 's/^ *//')"

echo "== 4. exact names are not prefixes: 'hsat' alone matches nothing"
if run t4 --censat_blacklist_classes 'hsat'; then fail "run 4 should fail"; fi
echo "   ok"

echo "== 5. -stub-run"
run t5 -stub-run || { tail -20 t5.log; fail "stub run"; }
echo "   ok"
echo PASS
