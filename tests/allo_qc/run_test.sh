#!/bin/bash
# Test of bin/allo_qc_fragments.py + bedtools labelling + bin/allo_qc_tally.py on a synthetic fixture.
# Needs python3 with pysam and numpy, and bedtools, on PATH. Usage: bash tests/allo_qc/run_test.sh [outdir]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BIN=$HERE/../../bin
OUT=${1:-$HERE/../out/allo_qc}
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
fail() { echo "FAIL: $*" >&2; exit 1; }

python3 "$HERE/make_fixture.py" fix
label() {   # same command as modules/local/allo_qc_label.nf
    gzip -dc "$1" | bedtools intersect -a stdin -b fix/censat.bed -loj | gzip -c > "$2"
}
run_all() {   # $1 = censat bed
    python3 "$BIN/allo_qc_fragments.py" --mode candidates --bam fix/candidates.bam --run-id S1_T1 --out cand.bed.gz --counts cand.counts.tsv
    python3 "$BIN/allo_qc_fragments.py" --mode allo --bam fix/allo.bam --run-id S1_T1 --out allo.bed.gz --counts allo.counts.tsv
    gzip -dc cand.bed.gz | bedtools intersect -a stdin -b "$1" -loj | gzip -c > cand.lab.gz
    gzip -dc allo.bed.gz | bedtools intersect -a stdin -b "$1" -loj | gzip -c > allo.lab.gz
    python3 "$BIN/allo_qc_tally.py" --sample S1_REP1 --candidates cand.lab.gz --allo allo.lab.gz \
        --counts cand.counts.tsv allo.counts.tsv --tolerances 0,6 --replicates 200 --seed 1 --ci 95 \
        --max-alignments 25 --prefix S1_REP1
}

echo "== 1. full run"
run_all fix/censat.bed
python3 - <<'E' || fail "expected values"
import csv, math
rows = {(r["tolerance"], r["level"], r["censat_class"]): r
        for r in csv.DictReader(open("S1_REP1.allo_qc.censat.tsv"), delimiter="\t")}
bad = 0
for e in csv.DictReader(open("fix/expected.tsv"), delimiter="\t"):
    got = float(rows[(e["tolerance"], e["level"], e["censat_class"])][e["column"]])
    want = float(e["value"])
    ok = math.isclose(got, want, rel_tol=1e-5, abs_tol=1e-9)
    print("  %-4s %-9s %-17s %-27s want %-10.6g got %-10.6g %s" % (e["tolerance"], e["level"], e["censat_class"], e["column"], want, got, "ok" if ok else "MISMATCH"))
    bad += not ok
levels = {k[1] for k in rows}
if levels != {"primary", "secondary"}:
    print("  levels:", levels); bad += 1
want_sec = {"SA", "SB", "S1H1L", "no_secondary"}
got_sec = {k[2] for k in rows if k[1] == "secondary"}
if got_sec != want_sec:
    print("  secondary rows %s, want %s" % (sorted(got_sec), sorted(want_sec))); bad += 1
# random interval must contain the exact expectation and be centred on it
for (t, lv, c), r in rows.items():
    lo, hi, m, ex = (float(r[k]) for k in ("pct_random_lo", "pct_random_hi", "pct_random_mean", "pct_expected_random"))
    if not (lo - 1e-9 <= ex <= hi + 1e-9 and lo <= m <= hi):
        print("  interval does not contain expectation:", t, c, lo, ex, hi); bad += 1
    if abs(m - ex) > 0.05 * max(hi - lo, 1e-6) + 0.5:
        print("  random mean far from expectation:", t, c, m, ex); bad += 1
    if float(r["pct_upper"]) > 100 + 1e-9:
        print("  upper bound above 100%:", t, lv, c, r["pct_upper"]); bad += 1
# shares add to 100 per tolerance (classes only, without any_CenSat)
for t in ("0", "6"):
    for col in ("pct_lower_unique_only", "pct_expected_random", "pct_random_mean", "pct_first_listed", "pct_allo"):
        s = sum(float(r[col]) for (tt, lv, c), r in rows.items() if tt == t and lv == "primary" and c != "any_CenSat")
        if col == "pct_lower_unique_only":
            continue
        if not math.isclose(s, 100, rel_tol=1e-6):
            print("  %s does not add to 100 at t=%s: %s" % (col, t, s)); bad += 1
summ = dict(l.rstrip("\n").split("\t") for l in open("S1_REP1.allo_qc.summary.tsv"))
for k, v in (("read_pairs_kept", "2450"), ("excluded_with_N", "50"), ("excluded_no_pair_alignment", "20"),
             ("read_pairs_with_max_alignments", "10"), ("multi_pairs_tol0", "910"), ("multi_pairs_tol6", "910"),
             ("allo_pairs_minus_kept_pairs", "0"), ("allo_pairs_Z", "610"), ("allo_pairs_A", "300")):
    if summ.get(k) != v:
        print("  summary %s = %s, want %s" % (k, summ.get(k), v)); bad += 1
gaps = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open("S1_REP1.allo_qc.score_gaps.tsv")}
if gaps["6"][1] != "300" or gaps["6"][3] != "300" or gaps["single_candidate"][3] != "1540" or gaps["all_tied"][3] != "610":
    print("  score gaps wrong:", gaps.get("6"), gaps.get("single_candidate"), gaps.get("all_tied")); bad += 1
raise SystemExit(bad)
E
echo "   expected values, intervals, totals, summary and score gaps: ok"

echo "== 2. same seed -> identical tables; other seed -> same expectation"
cp S1_REP1.allo_qc.censat.tsv first.tsv
python3 "$BIN/allo_qc_tally.py" --sample S1_REP1 --candidates cand.lab.gz --allo allo.lab.gz --counts cand.counts.tsv allo.counts.tsv \
    --tolerances 0,6 --replicates 200 --seed 1 --ci 95 --max-alignments 25 --prefix S1_REP1
cmp -s first.tsv S1_REP1.allo_qc.censat.tsv || fail "same seed gave different output"
python3 "$BIN/allo_qc_tally.py" --sample S1_REP1 --candidates cand.lab.gz --allo allo.lab.gz --counts cand.counts.tsv allo.counts.tsv \
    --tolerances 0,6 --replicates 200 --seed 2 --ci 95 --max-alignments 25 --prefix seed2
cmp -s first.tsv seed2.allo_qc.censat.tsv && fail "different seeds gave identical random columns"
diff <(cut -f1-6,10-13,17- first.tsv) <(cut -f1-6,10-13,17- seed2.allo_qc.censat.tsv) > /dev/null || fail "non-random columns changed with the seed"
echo "   ok"

echo "== 3. failures"
expect_fail() { local msg=$1; shift; if "$@" > err.txt 2>&1; then fail "should have failed: $msg"; fi
    grep -q "ERROR" err.txt || fail "no ERROR message: $msg"; echo "   $msg -> $(grep ERROR err.txt | head -1)"; }
sed 's/^chrA/1/' fix/censat.bed > badnames.bed
gzip -dc cand.bed.gz | bedtools intersect -a stdin -b badnames.bed -loj | gzip -c > cand.bad.gz
expect_fail "CenSat names do not match the genome" python3 "$BIN/allo_qc_tally.py" --sample S --candidates cand.bad.gz \
    --allo allo.lab.gz --counts cand.counts.tsv allo.counts.tsv --tolerances 0 --replicates 10 --seed 1 --ci 95 --max-alignments 25 --prefix bad
gzip -dc cand.lab.gz | awk 'NR != 7' | gzip -c > cand.lost.gz
expect_fail "a candidate line lost between steps" python3 "$BIN/allo_qc_tally.py" --sample S --candidates cand.lost.gz \
    --allo allo.lab.gz --counts cand.counts.tsv allo.counts.tsv --tolerances 0 --replicates 10 --seed 1 --ci 95 --max-alignments 25 --prefix bad
expect_fail "negative tolerance" python3 "$BIN/allo_qc_tally.py" --sample S --candidates cand.lab.gz \
    --allo allo.lab.gz --counts cand.counts.tsv allo.counts.tsv --tolerances -1 --replicates 10 --seed 1 --ci 95 --max-alignments 25 --prefix bad
ls bad.* > /dev/null 2>&1 && fail "outputs written by a failed run"
echo "   no outputs from failed runs: ok"
echo "PASS"
