#!/bin/bash
# Test: bin/features_to_bed.py shortens CenSat names over 255 characters (bedToBigBed's limit for the name field, hit by
# CenSat v2.1) without changing coordinates or classes, and keeps the secondary-class list (lstring) whole. If bedToBigBed is on PATH, the output must also convert.
# Needs python3. Usage: bash tests/features_to_bed/run_test.sh
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUT=$HERE/../out/features_to_bed
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
fail() { echo "FAIL: $*" >&2; exit 1; }
# A real CenSat v2.1 name (281 characters) between two short ones; BED9 like the CenSat release
LONG='censat_Y_13(COMP-subunit_RBMY_rnd-1_family-131,COMP-subunit_RBMY_rnd-1_family-154,COMP-subunit_RBMY_rnd-1_family-1589,COMP-subunit_RBMY_rnd-1_family-179,COMP-subunit_RBMY_rnd-1_family-60,COMP-subunit_TSPY_rnd-1_family-25,COMP-subunit_TSPY_rnd-1_family-82,HSAT5,SAT_rnd-1_family-10)'
printf "chrA\t100\t900\thsat2_1(x)\t0\t.\t100\t900\t0,0,0\nchrA\t1000\t2000\t%s\t0\t.\t1000\t2000\t0,0,0\nchrB\t50\t500\tct_1_1(p_arm)\t0\t.\t50\t500\t0,0,0\n" "$LONG" > censat.bed
printf "chrA\t5000\nchrB\t3000\n" > genome.sizes
python3 "$HERE/../../bin/features_to_bed.py" --format bed --type censat censat.bed genome.sizes prepared.bed 2> log.txt
grep -q "Shortened to 255 characters .*: 1 name fields" log.txt || { cat log.txt; fail "shortening not reported"; }
# the family column holds the CenSat secondary classes and is an lstring in the .as file: kept whole
SEC=${LONG#censat_Y_13(}; SEC=${SEC%)}
[ "$(awk -F'\t' 'NR == 2 { print $8 }' prepared.bed)" = "$SEC" ] || fail "secondary list changed: $(awk -F'\t' 'NR == 2 { print $8 }' prepared.bed)"
[ "$(cut -f8 prepared.bed | sed -n '1p;3p' | tr '\n' ' ')" = "x p_arm " ] || fail "secondary classes: $(cut -f8 prepared.bed | tr '\n' ' ')"
[ "$(cut -f7 prepared.bed | tr '\n' ' ')" = "hsat2 censat_Y ct " ] || fail "classes changed: $(cut -f7 prepared.bed | tr '\n' ' ')"
[ "$(awk -F'\t' '{ print length($4) }' prepared.bed | tr '\n' ' ')" = "10 255 13 " ] || fail "name lengths: $(awk -F'\t' '{ print length($4) }' prepared.bed | tr '\n' ' ')"
awk -F'\t' 'NR == 2 && $4 !~ /\.\.\.$/ { exit 1 }' prepared.bed || fail "shortened name does not end in '...'"
[ "$(cut -f1-3 prepared.bed | tr '\n' ' ')" = "chrA	100	900 chrA	1000	2000 chrB	50	500 " ] || fail "coordinates changed"
python3 "$HERE/../../bin/features_to_bed.py" --format bed --type censat prepared.bed genome.sizes reread.bed 2> reread.log
cmp -s prepared.bed reread.bed || fail "re-reading the prepared BED changes it"
echo "   long name shortened to 255 characters; classes and coordinates unchanged: ok"
if command -v bedToBigBed > /dev/null; then
    bedToBigBed -type=bed6+2 -as="$HERE/../../assets/feature_bed6plus2.as" -tab prepared.bed genome.sizes out.bb > bb.log 2>&1 \
        || { cat bb.log; fail "bedToBigBed rejected the prepared BED"; }
    echo "   bedToBigBed accepts it: ok"
else
    echo "   (bedToBigBed not on PATH: conversion not tested)"
fi
echo PASS
