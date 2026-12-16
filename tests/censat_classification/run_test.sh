#!/bin/bash
# Test of the CenSat reclassification (assets/censat_class_map.tsv) and secondary-class parsing in both readers:
# FEATURES_TO_BED (BED) and BIGBED_TO_BED (user BigBed without class column; pipeline BigBed with class/family), plus
# the classification summary and the primary-class blacklist.
# Needs: nextflow (25.10.2), python3, bedtools, bedToBigBed and bigBedToBed on PATH. Usage: run_test.sh [NEXTFLOW]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
NXF=${1:-nextflow}
OUT=$HERE/../out/censat_classification
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
fail() { echo "FAIL: $*" >&2; exit 1; }
for t in bedToBigBed bigBedToBed bedtools; do command -v $t > /dev/null || fail "$t not on PATH"; done
python3 "$HERE/make_fixture.py" fix
# user-style BigBed: plain bed9, no class or family fields (names up to 255 characters are all bedToBigBed allows, so
# the long name is shortened here; its secondary list is then checked only on the BED and pipeline paths)
awk -F'\t' 'BEGIN { OFS = "\t" } { if (length($4) > 255) $4 = substr($4, 1, 252) "..."; print }' fix/censat.bed \
    | LC_ALL=C sort -k1,1 -k2,2n > raw9.bed
bedToBigBed -type=bed9 -tab raw9.bed fix/genome.sizes fix/censat_raw.bb > bb1.log 2>&1 || { cat bb1.log; fail "bedToBigBed (bed9)"; }
# the pipeline-made BigBed is built from FEATURES_TO_BED's output, so run FEATURES_TO_BED first through the script
python3 "$HERE/../../bin/features_to_bed.py" --format bed --type censat --class-map "$HERE/../../assets/censat_class_map.tsv" \
    fix/censat.bed fix/genome.sizes prep.bed 2> prep.log || { cat prep.log; fail "features_to_bed.py"; }
bedToBigBed -type=bed6+2 -as="$HERE/../../assets/feature_bed6plus2.as" -tab prep.bed fix/genome.sizes fix/censat_pipeline.bb \
    > bb2.log 2>&1 || { cat bb2.log; fail "bedToBigBed rejected the prepared BED (bed6+2, lstring family)"; }
"$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --fixture "$OUT/fix" --outdir "$OUT/results" -ansi-log false > nf.log 2>&1 \
    || { tail -40 nf.log; fail "nextflow run"; }
R=$OUT/results
LC_ALL=C sort -k1,1 -k2,2n fix/expected.tsv > expected.sorted.tsv

echo "== 1. BED path: primary + secondary classes"
cut -f1-3,7,8 "$R/bed/censat.prepared.bed" > got_bed.tsv
diff expected.sorted.tsv got_bed.tsv || fail "BED path classes differ from expected"
echo "   ok"

echo "== 2. pipeline BigBed round trip keeps the classes and the full secondary list (lstring)"
cut -f1-3,7,8 "$R/pipe_bb/pipe.features.bed" > got_pipe.tsv
diff expected.sorted.tsv got_pipe.tsv || fail "pipeline BigBed classes differ"
echo "   ok"

echo "== 3. user BigBed (no class column): same rules in the awk reader"
cut -f1-3,7,8 "$R/raw_bb/raw.features.bed" > got_raw.tsv
# the long name was cut to 255 characters for bed9, so its secondary list is cut too: compare it on primary only
awk -F'\t' 'BEGIN { OFS = "\t" } $3 == 3500 { $5 = "LONG" } { print }' expected.sorted.tsv > exp_raw.tsv
awk -F'\t' 'BEGIN { OFS = "\t" } $3 == 3500 { $5 = "LONG" } { print }' got_raw.tsv > got_raw2.tsv
diff exp_raw.tsv got_raw2.tsv || fail "user BigBed classes differ from the BED path"
echo "   ok"

echo "== 4. summary"
S=$R/bed/censat.censat_classification.txt
[ -s "$S" ] || fail "no summary"
grep -q "Features on this genome's chromosomes: 14" "$S" || fail "feature count"
grep -q "With at least one secondary class:    12 " "$S" || fail "secondary count: $(grep 'With at least' "$S")"
grep -Eq "^  gsat_Y +gsat +merged +1 +100 *$" "$S" || fail "gsat_Y merge not reported"
grep -Eq "^  hor_X +hor_X +kept separate \(map\) +1 +200 *$" "$S" || fail "hor_X kept separate not reported"
grep -Eq "^  GSATII +3 +1000 +2 +censat,gsat *" "$S" || fail "GSATII across primary classes: $(grep '^  GSATII' "$S")"
grep -q "Ending in 'L': 2 secondary classes, 2 features" "$S" || fail "L count: $(grep "Ending in 'L'" "$S")"
grep -q "repeated_entry (the same secondary class twice in one name): 1 features" "$S" || fail "repeated entry not flagged"
grep -q "unusual_characters (characters other than letters, digits and _ . / + -): 0 features" "$S" || fail "unusual characters"
L=$R/bed/censat.censat_secondary.tsv
[ "$(awk -F'\t' 'NR > 1 && $5 == "censat_Y"' "$L" | wc -l)" -eq 13 ] || fail "long table: censat_Y should have 13 secondary rows"
echo "   ok"

echo "== 5. blacklist uses primary classes only ('gsat,censat')"
B=$R/blacklist/censat_blacklist.bed
# gsat (incl. merged gsat_Y) and censat (incl. merged censat_X); not censat_Y (separate primary class)
[ "$(awk '{ s += $3 - $2 } END { print s }' "$B")" = $((800 + 100 + 100 + 100)) ] || fail "blacklist bp: $(cat "$B")"
grep -q "^chrY	500	3500" "$B" && fail "censat_Y must not match 'censat'"
echo "   ok"

echo "== 6. -stub-run"
"$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --fixture "$OUT/fix" --outdir "$OUT/stub" -stub-run -ansi-log false > stub.log 2>&1 \
    || { tail -40 stub.log; fail "-stub-run"; }
echo "   ok"
echo PASS
