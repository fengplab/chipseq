#!/bin/bash
# Test of the CenSat reclassification (assets/censat_class_map.tsv), secondary classes and secondary-class rules
# (assets/censat_secondary_rules.tsv): BED source, user BigBed (BIGBED_TO_SOURCE_BED + FEATURES_TO_BED), BigBed from
# an older pipeline version, pipeline BigBed (BIGBED_TO_BED), the summary and the primary-class blacklist.
# Needs: nextflow (25.10.2), python3, bedtools, bedToBigBed and bigBedToBed on PATH. Usage: run_test.sh [NEXTFLOW]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
NXF=${1:-nextflow}
OUT=$HERE/../out/censat_classification
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
fail() { echo "FAIL: $*" >&2; exit 1; }
for t in bedToBigBed bigBedToBed bedtools; do command -v $t > /dev/null || fail "$t not on PATH"; done
ASSETS=$HERE/../../assets
python3 "$HERE/make_fixture.py" fix
# user-style BigBed: plain bed9 (bedToBigBed allows names up to 255 characters, so the long name is cut here)
awk -F'\t' 'BEGIN { OFS = "\t" } { if (length($4) > 255) $4 = substr($4, 1, 252) "..."; print }' fix/censat.bed \
    | LC_ALL=C sort -k1,1 -k2,2n > raw9.bed
bedToBigBed -type=bed9 -tab raw9.bed fix/genome.sizes fix/censat_raw.bb > bb1.log 2>&1 || { cat bb1.log; fail "bedToBigBed (bed9)"; }
# BigBed as built by the previous pipeline version (family = full feature name)
LC_ALL=C sort -k1,1 -k2,2n fix/censat_old.bed > old.bed
bedToBigBed -type=bed6+2 -as="$ASSETS/feature_bed6plus2.as" -tab old.bed fix/genome.sizes fix/censat_old_pipeline.bb \
    > bb3.log 2>&1 || { cat bb3.log; fail "bedToBigBed (old pipeline BigBed)"; }
# pipeline BigBed, built from this version's FEATURES_TO_BED output
python3 "$HERE/../../bin/features_to_bed.py" --format bed --type censat --class-map "$ASSETS/censat_class_map.tsv" \
    --secondary-rules "$ASSETS/censat_secondary_rules.tsv" fix/censat.bed fix/genome.sizes prep.bed 2> prep.log \
    || { cat prep.log; fail "features_to_bed.py"; }
bedToBigBed -type=bed6+2 -as="$ASSETS/feature_bed6plus2.as" -tab prep.bed fix/genome.sizes fix/censat_pipeline.bb \
    > bb2.log 2>&1 || { cat bb2.log; fail "bedToBigBed rejected the prepared BED (bed6+2, lstring family)"; }
"$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --fixture "$OUT/fix" --outdir "$OUT/results" -ansi-log false > nf.log 2>&1 \
    || { tail -40 nf.log; fail "nextflow run"; }
R=$OUT/results
LC_ALL=C sort -k1,1 -k2,2n fix/expected.tsv > expected.sorted.tsv

echo "== 1. BED source: primary classes and secondary classes after the rules"
cut -f1-3,7,8 "$R/bed/censat.prepared.bed" > got_bed.tsv
diff expected.sorted.tsv got_bed.tsv || fail "BED path classes differ from expected"
echo "   ok"

echo "== 2. pipeline BigBed (BIGBED_TO_BED) keeps classes and the full secondary list (lstring)"
cut -f1-3,7,8 "$R/pipe_bb/pipe.features.bed" > got_pipe.tsv
diff expected.sorted.tsv got_pipe.tsv || fail "pipeline BigBed classes differ"
echo "   ok"

echo "== 3. user BigBed (bed9) -> BIGBED_TO_SOURCE_BED -> FEATURES_TO_BED: same classes"
cut -f1-3,7,8 "$R/raw_bb/censat.prepared.bed" > got_raw.tsv
# the long name was cut to 255 characters for bed9, so its secondary list is cut too: compare it on primary only
awk -F'\t' 'BEGIN { OFS = "\t" } $3 == 3500 { $5 = "LONG" } { print }' expected.sorted.tsv > exp_raw.tsv
awk -F'\t' 'BEGIN { OFS = "\t" } $3 == 3500 { $5 = "LONG" } { print }' got_raw.tsv > got_raw2.tsv
diff exp_raw.tsv got_raw2.tsv || fail "user BigBed classes differ from the BED path"
[ -s "$R/raw_bb/censat.censat_classification.txt" ] || fail "no summary on the BigBed path"
echo "   ok"

echo "== 4. BigBed from an older pipeline version (family = full name): classes derived again, in full"
cut -f1-3,7,8 "$R/old_bb/censat.prepared.bed" > got_old.tsv
diff expected.sorted.tsv got_old.tsv || fail "old pipeline BigBed classes differ"
echo "   ok"

echo "== 5. summary"
S=$R/bed/censat.censat_classification.txt
grep -q "Features on this genome's chromosomes: 33" "$S" || fail "feature count"
grep -q "With at least one secondary class:    30 " "$S" || fail "secondary count: $(grep 'With at least' "$S")"
grep -Eq "^  gsat_Y +gsat +merged +1 +100 *$" "$S" || fail "gsat_Y merge not reported"
grep -Eq "^  hor_X +hor_X +kept separate \(map\) +1 +200 *$" "$S" || fail "hor_X kept separate not reported"
# rules table: every rule changed at least one fixture feature
grep -q "RULES THAT CHANGED NOTHING" "$S" && fail "a rule changed nothing: $(grep 'RULES THAT' "$S")"
grep -Eq "^  [0-9]+ +continue +hor +\^\[A-Z\]\\$ +- +2 *$" "$S" || fail "continue rule count: $(grep ' continue ' "$S")"
grep -Eq "^  [0-9]+ +regex +\* +S0\(\[0-9\]\.\*\) +S\\\\1 +1 *$" "$S" || fail "regex rule count: $(grep ' regex ' "$S")"
grep -Eq "^  GSATII +4 +[0-9]+ +2 +censat,gsat" "$S" || fail "GSATII across primary classes: $(grep '^  GSATII ' "$S")"
grep -q "fragment_without_base (a 'continue' fragment with no entry before it): 1 features" "$S" || fail "fragment without base"
grep -q "numeric_only_entry (an entry that is only digits (after the rules)): 1 features" "$S" || fail "numeric-only entry"
grep -q "repeated_entry (the same secondary class twice in one name (after the rules)): 1 features" "$S" || fail "repeated entry"
grep -q "unusual_characters (characters other than letters, digits and _ . / + -): 0 features" "$S" || fail "unusual characters"
L=$R/bed/censat.censat_secondary.tsv
[ "$(head -1 "$L" | cut -f10)" = description ] || fail "long table has no description column"
awk -F'\t' '$7 == "rnd-6_family-13720" { f = 1; if ($10 != "rnd-6_family-13719,20") exit 1 } END { exit !f }' "$L" \
    || fail "long table: description of the 13719,20 feature"
[ "$(awk -F'\t' 'NR > 1 && $5 == "censat_Y" && $3 == 3500' "$L" | wc -l)" -eq 13 ] || fail "long table: censat_Y should have 13 secondary rows"
echo "   ok"

echo "== 6. blacklist uses primary classes only ('gsat,censat')"
B=$R/blacklist/censat_blacklist.bed
# gsat (incl. merged gsat_Y) and censat (incl. merged censat_X); not censat_Y (separate primary class)
WANT=$(awk -F'\t' '$4 == "gsat" || $4 == "censat" { s += $3 - $2 } END { print s }' fix/expected.tsv)
[ "$(awk '{ s += $3 - $2 } END { print s }' "$B")" = "$WANT" ] || fail "blacklist bp: $(awk '{ s += $3 - $2 } END { print s }' "$B"), want $WANT"
grep -q "^chrY	500	3500" "$B" && fail "censat_Y must not match 'censat'"
echo "   ok"

echo "== 7. a raw CenSat BigBed given to BIGBED_TO_BED stops the run"
if "$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --fixture "$OUT/fix" --outdir "$OUT/raw_err" --raw_into_bigbed_to_bed \
    -ansi-log false > raw_err.log 2>&1; then fail "BIGBED_TO_BED accepted a raw CenSat BigBed"; fi
grep -q "the CenSat BigBed has no class column" raw_err.log || { tail -20 raw_err.log; fail "no error message"; }
echo "   ok"

echo "== 8. -stub-run"
"$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --fixture "$OUT/fix" --outdir "$OUT/stub" -stub-run -ansi-log false > stub.log 2>&1 \
    || { tail -40 stub.log; fail "-stub-run"; }
echo "   ok"
echo PASS
