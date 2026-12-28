#!/bin/bash
# Test of the alignment screen (--screen) on a synthetic fixture (tests/screen/make_fixture.py), with the pipeline's
# own conf/modules.config: subsampling, trimming, Bowtie2 with the main workflow's settings, rates and SEs,
# re-sampling, run/library tables, IP-input flags, and BLAST of failing runs against a tiny local database.
# Needs on PATH: nextflow 25.10.2, python3, seqtk, trim_galore (+cutadapt, fastqc), bowtie2, bowtie2-build, samtools,
# makeblastdb, blastn, blastdbcmd. Usage: run_test.sh [NEXTFLOW]
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
NXF=${1:-nextflow}
OUT=$HERE/../out/screen
mkdir -p "$OUT"
cd "$OUT"
find . -mindepth 1 -maxdepth 1 ! -name defaults.config -exec rm -rf {} +
fail() { echo "FAIL: $*" >&2; exit 1; }
for t in seqtk trim_galore cutadapt fastqc bowtie2 bowtie2-build samtools makeblastdb blastn blastdbcmd; do
    command -v $t > /dev/null || fail "$t not on PATH"
done

# the pipeline's parameter defaults, read by conf/modules.config (included by the harness config)
"$NXF" config -flat "$HERE/../.." | grep '^params\.' | grep -v '^params\.genomes\.' > defaults.config
grep -q '^params.screen_reads = 100000' defaults.config || fail "screen defaults not found in nextflow.config"

python3 "$HERE/make_fixture.py" fix
mkdir idx
bowtie2-build -q fix/genome.fa idx/genome > /dev/null
# tiny BLAST database: the contaminant only (taxid 562); taxdb is a placeholder, so names fall back to taxids
mkdir -p db/mini
printf 'contamA\t562\n' > db/taxmap.txt
makeblastdb -in fix/contamA.fa -dbtype nucl -parse_seqids -taxid_map db/taxmap.txt -out db/mini/mini > db/makeblastdb.log
echo placeholder > db/mini/taxdb.btd

run() {
    "$NXF" run "$HERE/main.nf" -c "$HERE/nextflow.config" --input fix/samplesheet.csv --fasta fix/genome.fa \
        --bowtie2_index idx --viral_contigs fix/viral_contigs.tsv --excluded_contigs fix/excluded_contigs.txt \
        --outdir results -ansi-log false "$@"
}
run --screen_blast_db db/mini > nf.log 2>&1 || { grep -v JAVA nf.log | tail -40; fail "nextflow run"; }
R=results/screen

echo "== 1. Bowtie2 got the main workflow's settings (with_allo: -k 25 --no-mixed --no-discordant; read group)"
for d in $(grep -l 'bowtie2 \\' work/*/*/.command.sh | xargs -n1 dirname); do
    grep -q -- '-k 25 --no-mixed --no-discordant' $d/.command.sh || grep -q 'SE_INPUT' $d/.command.sh || fail "Bowtie2 args in $d"
    grep -q -- '--rg-id' $d/.command.sh || fail "no read group in $d"
done
grep -l 'bowtie2 \\' work/*/*/.command.sh | xargs grep -l SE_INPUT | xargs grep -q -- '-k 25' || fail "single-end -k"
echo "   ok"

echo "== 2. run table"
python3 - "$R/screen_runs.tsv" "$R/screen_libraries.tsv" <<'PY' || fail "tables"
import csv, math, sys
runs = {r["run_id"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
libs = {r["library"]: r for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
truth = {"INPUT_A_REP1_T1": .90, "INPUT_A_REP1_T2": .80, "IP_A_REP1_T1": .95, "INPUT_B_REP1_T1": .30,
         "IP_B_REP1_T1": .90, "BORDER_REP1_T1": .585, "SE_INPUT_REP1_T1": .80, "BORDER_P_REP1_T1": .601}
want = {"INPUT_A_REP1_T1": ("PASS", "NA"), "INPUT_A_REP1_T2": ("PASS", "NA"), "IP_A_REP1_T1": ("PASS", "NA"),
        "INPUT_B_REP1_T1": ("FAIL", "NA"), "IP_B_REP1_T1": ("PASS", "INPUT_FAILED"),
        "BORDER_REP1_T1": ("FAIL", "RESAMPLED"), "SE_INPUT_REP1_T1": ("PASS", "NA"),
        "BORDER_P_REP1_T1": ("PASS_ON_RESAMPLE", "RESAMPLED")}
bad = 0
assert set(runs) == set(truth), sorted(runs)
for rid, r in runs.items():
    st = (r["status"], r["flags"])
    p = float(r["final_pct_aligned"]) / 100
    se = float(r["final_se_pct"]) / 100
    n = int(r["second_fragments_after_trim"] if r["second_seed"] != "NA" else r["first_fragments_after_trim"])
    se_want = math.sqrt(p * (1 - p) / n)
    ok = st == want[rid] and abs(p - truth[rid]) < 4 * se_want + 1e-9 and abs(se - se_want) < 1e-5
    # the host/viral/excluded split adds up to the aligned rate; viral ~10%, chrM ~5% of aligned fragments
    split = sum(float(r[c]) for c in ("pct_host", "pct_viral", "pct_excluded_contigs")) / 100
    ok = ok and abs(split - p) < 1e-3 and 0.05 < float(r["pct_viral"]) / (100 * p) < 0.15
    ok = ok and int(r["total_fragments"]) == 4000 and int(r["first_sampled_fragments"]) == 2000
    print("  %-17s %-16s %-12s %.4f (truth %.3f) SE %.4f %s" % (rid, st[0], st[1], p, truth[rid], se, "ok" if ok else "MISMATCH"))
    bad += not ok
# re-sampling: only the two borderline runs, with seed 2, and the second rate decides
for rid in ("BORDER_REP1_T1", "BORDER_P_REP1_T1"):
    r = runs[rid]
    t = float(r["threshold_pct"]); p1 = float(r["first_pct_aligned"]); se1 = float(r["first_se_pct"])
    bad += not (r["second_seed"] == "2" and p1 < t and t - p1 < 2.576 * se1)
    bad += not (r["final_pct_aligned"] == r["second_pct_aligned"])
bad += not (runs["BORDER_P_REP1_T1"]["first_pct_aligned"] == "59.8000" and runs["BORDER_P_REP1_T1"]["second_pct_aligned"] == "60.3000")
for rid, r in runs.items():
    if rid not in ("BORDER_REP1_T1", "BORDER_P_REP1_T1"):
        bad += r["second_seed"] != "NA"
# libraries: pooled rate weighted by run size; IP flags
a = libs["INPUT_A_REP1"]
p_pool = (float(runs["INPUT_A_REP1_T1"]["final_pct_aligned"]) + float(runs["INPUT_A_REP1_T2"]["final_pct_aligned"])) / 2
se_pool = math.sqrt(sum((0.5 * float(runs[k]["final_se_pct"])) ** 2 for k in ("INPUT_A_REP1_T1", "INPUT_A_REP1_T2")))
bad += not (a["n_runs"] == "2" and abs(float(a["pooled_pct_aligned"]) - p_pool) < 1e-3 and abs(float(a["pooled_se_pct"]) - se_pool) < 1e-3)
want_lib = {"INPUT_A_REP1": ("PASS", "NA"), "IP_A_REP1": ("PASS", "NA"), "INPUT_B_REP1": ("FAIL", "RUN_FAILED"),
            "IP_B_REP1": ("PASS", "INPUT_FAILED"), "BORDER_REP1": ("FAIL", "RUN_FAILED"),
            "SE_INPUT_REP1": ("PASS", "NA"), "BORDER_P_REP1": ("PASS", "RUN_PASSED_ON_RESAMPLE")}
for lib, w in want_lib.items():
    got = (libs[lib]["status"], libs[lib]["flags"])
    print("  library %-14s %-5s %s" % (lib, got[0], got[1]))
    bad += got != w
sys.exit(1 if bad else 0)
PY
echo "   ok"

echo "== 3. BLAST of failing runs (final subsample), against the local database"
B=$R/blast/screen_blast_organisms.tsv
[ -s "$B" ] || fail "no combined BLAST table"
awk -F'\t' 'NR > 1 { print $2 }' "$B" | sort -u > blasted.txt
printf 'BORDER_REP1_T1\nINPUT_B_REP1_T1\n' | diff - blasted.txt || fail "BLAST should cover exactly the two failing runs"
# INPUT_B's unaligned reads are contamA (taxid 562); BORDER's are random sequence (no hit)
awk -F'\t' '$2 == "INPUT_B_REP1_T1" && $6 == "taxid:562" && $3 == 200 && $8 == 200 { f = 1 } END { exit !f }' "$B" || fail "INPUT_B contaminant: $(grep INPUT_B "$B")"
awk -F'\t' '$2 == "BORDER_REP1_T1" && $6 == "no_hit" && $8 == 200 { f = 1 } END { exit !f }' "$B" || fail "BORDER no hits: $(grep BORDER_REP1 "$B")"
grep -q "Database: .*contamA" $R/blast/mini.blastdb_info.txt || fail "BLAST database info"
echo "   ok"

echo "== 4. outputs and logs"
[ "$(ls $R/bowtie2_logs/*.screen2.bowtie2.log | wc -l)" -eq 2 ] || fail "two second-subsample Bowtie2 logs expected"
[ -s $R/pipeline_info/screen_software_versions.yml ] || fail "versions"
[ ! -d results/trimgalore ] && [ ! -d results/bowtie2 ] || fail "screen files leaked into main results folders"
echo "   ok"

echo "== 5. database folder that exists but is incomplete: the run stops before any BLAST"
mkdir -p db/broken
if run --screen_blast_db db/broken > broken.log 2>&1; then fail "an incomplete database folder was accepted"; fi
grep -q "does not hold a complete 'mini' database" broken.log || { tail -20 broken.log; fail "no clear error"; }
echo "   ok"

echo "== 6. -stub-run with a missing database (download step stubbed)"
run --screen_blast_db "$OUT/stubdb/blast/mini" -stub-run --outdir stub > stub.log 2>&1 || { tail -30 stub.log; fail "-stub-run"; }
grep -q "BLAST_DB_DOWNLOAD" stub.log || fail "download step did not run in the stub run"
[ -e stubdb/blast/mini/mini.nal ] || fail "stub download not stored in the database folder"
echo "   ok"
echo PASS
