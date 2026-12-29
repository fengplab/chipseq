#!/usr/bin/env python3
"""Unit tests for bin/screen_run_stats.py and bin/screen_summary.py: decision boundaries, SE, single-end logs,
LOW_READS, INPUT_MISSING, and inconsistent inputs. Usage: test_scripts.py (from any directory)."""
import csv
import math
import os
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin")
PE_LOG = """{n} reads; of these:
  {n} (100.00%) were paired; of these:
    {z} ({pz:.2f}%) aligned concordantly 0 times
    {k1} ({p1:.2f}%) aligned concordantly exactly 1 time
    {k2} ({p2:.2f}%) aligned concordantly >1 times
{rate}% overall alignment rate
"""
SE_LOG = """{n} reads; of these:
  {n} (100.00%) were unpaired; of these:
    {z} ({pz:.2f}%) aligned 0 times
    {k1} ({p1:.2f}%) aligned exactly 1 time
    {k2} ({p2:.2f}%) aligned >1 times
{rate}% overall alignment rate
"""
failures = 0


def check(name, cond):
    global failures
    print("  %-62s %s" % (name, "ok" if cond else "FAIL"))
    failures += not cond


def run_stats(d, n, k, attempt=1, single=False, sampled=None, requested=None, total=10000, contigs=None, extra=()):
    k1, k2 = k - k // 3, k // 3
    with open(os.path.join(d, "log"), "w") as fh:
        fh.write((SE_LOG if single else PE_LOG).format(n=n, z=n - k, k1=k1, k2=k2, rate=0, pz=100.0 * (n - k) / n,
                                                     p1=100.0 * k1 / n, p2=100.0 * k2 / n))
    with open(os.path.join(d, "sub"), "w") as fh:
        fh.write("total_fragments\tsampled_fragments\n%d\t%d\n" % (total, sampled if sampled is not None else n))
    with open(os.path.join(d, "cc"), "w") as fh:
        for c, v in (contigs or {"chr1": k}).items():
            fh.write("%s\t%d\n" % (c, v))
    out = os.path.join(d, "stats_%d_%d_%d.tsv" % (n, k, attempt))
    cmd = [sys.executable, os.path.join(BIN, "screen_run_stats.py"), "--run-id", "R_T1", "--library", "R",
           "--attempt", str(attempt), "--seed", "1", "--requested", str(requested or n), "--subsample", d + "/sub",
           "--bowtie2-log", d + "/log", "--contig-counts", d + "/cc", "--threshold", "60", "--z", "2.576",
           "--out", out] + (["--single-end"] if single else []) + list(extra)
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode:
        return None, p.stderr
    return list(csv.DictReader(open(out), delimiter="\t"))[0], p.stderr


with tempfile.TemporaryDirectory() as d:
    print("screen_run_stats.py")
    r, _ = run_stats(d, 1000, 600)
    check("exactly at threshold (60.0%) -> PASS", r["decision"] == "PASS")
    se = 100 * math.sqrt(0.599 * 0.401 / 1000)
    r, _ = run_stats(d, 1000, 599)
    check("59.9%%, within 2.576 SE (%.2f) -> RESAMPLE" % (2.576 * se), r["decision"] == "RESAMPLE")
    check("SE = sqrt(p(1-p)/n), no finite-population correction", abs(float(r["se_pct"]) - se) < 1e-3)
    # 2.576 * SE at p ~ 0.56, n = 1000: ~4.04 points -> 56.0% is within, 55.9% is not (60 - 55.9 = 4.1)
    r, _ = run_stats(d, 1000, 560)
    check("56.0% (60 - 56 = 4.0 < 2.576 SE = 4.04) -> RESAMPLE", r["decision"] == "RESAMPLE")
    r, _ = run_stats(d, 1000, 550)
    check("55.0% (outside 2.576 SE) -> FAIL", r["decision"] == "FAIL")
    r, _ = run_stats(d, 1000, 599, attempt=2)
    check("second subsample never re-samples -> FAIL", r["decision"] == "FAIL")
    r, _ = run_stats(d, 500, 400, single=True)
    check("single-end log: 400/500 = 80% -> PASS", r["decision"] == "PASS" and r["pct_aligned"] == "80.0000")
    r, _ = run_stats(d, 1000, 700, contigs={"chr1": 500, "vir1": 150, "chrM": 50},
                     extra=["--viral", d + "/viral", "--excluded", d + "/excl"]) if (
        open(d + "/viral", "w").write("vir1\t100\tv\n") and open(d + "/excl", "w").write("vir1\t100\nchrM\t50\n")) else (None, "")
    check("host / viral / excluded split", r and (r["pct_host"], r["pct_viral"], r["pct_excluded_contigs"]) == ("50.0000", "15.0000", "5.0000"))
    r, err = run_stats(d, 1000, 700, contigs={"chr1": 690})
    check("contig counts that disagree with the Bowtie2 log -> error", r is None and "aligned fragments by contig" in err)
    r, err = run_stats(d, 1000, 700, sampled=900)
    check("more fragments in the log than sampled -> error", r is None and "only 900 were sampled" in err)

    print("screen_summary.py")
    rows = {}

    def stats_row(rid, lib, attempt, pct, se, decision, typ="input", ctrl="NA", ab="NA", total=1000, sampled=100, req=100):
        p = os.path.join(d, "s_%s_%d.tsv" % (rid, attempt))
        cols = ["run_id", "library", "type", "antibody", "control", "layout", "attempt", "seed", "requested_fragments",
                "total_fragments", "sampled_fragments", "fragments_after_trim", "aligned_fragments", "pct_aligned",
                "se_pct", "pct_host", "pct_viral", "pct_excluded_contigs", "threshold_pct", "z", "decision"]
        vals = [rid, lib, typ, ab, ctrl, "paired", attempt, attempt, req, total, sampled, sampled, 0, pct, se, pct, 0, 0,
                60, 2.576, decision]
        with open(p, "w") as fh:
            fh.write("\t".join(cols) + "\n" + "\t".join(str(v) for v in vals) + "\n")
        return p

    def summary(paths, extra=()):
        o1, o2 = os.path.join(d, "runs.tsv"), os.path.join(d, "libs.tsv")
        p = subprocess.run([sys.executable, os.path.join(BIN, "screen_summary.py")] + paths +
                           ["--threshold", "60", "--out-runs", o1, "--out-libraries", o2] + list(extra),
                           capture_output=True, text=True)
        if p.returncode:
            return None, None, p.stderr
        return ({r["run_id"]: r for r in csv.DictReader(open(o1), delimiter="\t")},
                {r["library"]: r for r in csv.DictReader(open(o2), delimiter="\t")}, p.stderr)

    paths = [stats_row("IN_T1", "IN", 1, 59.0, 1.0, "RESAMPLE"), stats_row("IN_T1", "IN", 2, 61.0, 1.0, "PASS"),
             stats_row("IN_T2", "IN", 1, 50.0, 2.0, "FAIL", total=3000, sampled=80),
             stats_row("IP_T1", "IP", 1, 90.0, 1.0, "PASS", typ="IP", ab="AB", ctrl="IN"),
             stats_row("IP2_T1", "IP2", 1, 90.0, 1.0, "PASS", typ="IP", ab="AB", ctrl="GONE")]
    runs, libs, err = summary(paths)
    check("PASS_ON_RESAMPLE uses the second subsample", runs["IN_T1"]["status"] == "PASS_ON_RESAMPLE" and runs["IN_T1"]["final_pct_aligned"] == "61.0")
    check("LOW_READS when fewer fragments than requested", "LOW_READS" in runs["IN_T2"]["flags"])
    # pooled = 0.25 * 61 + 0.75 * 50 = 52.75; SE = sqrt(0.25^2 * 1 + 0.75^2 * 4) = 1.5207
    check("pooled rate weighted by run size (52.75)", libs["IN"]["pooled_pct_aligned"] == "52.7500")
    check("pooled SE = sqrt(sum w^2 SE^2) (1.5207)", libs["IN"]["pooled_se_pct"] == "1.5207")
    check("library flags: RUN_FAILED, RUN_PASSED_ON_RESAMPLE, LOW_READS",
          libs["IN"]["status"] == "FAIL" and libs["IN"]["flags"] == "RUN_FAILED,RUN_PASSED_ON_RESAMPLE,LOW_READS")
    check("IP whose input failed -> INPUT_FAILED (library and run)", libs["IP"]["flags"] == "INPUT_FAILED" and runs["IP_T1"]["flags"] == "INPUT_FAILED")
    check("IP whose input is not in the samplesheet -> INPUT_MISSING", libs["IP2"]["flags"] == "INPUT_MISSING")
    _, _, err = summary([stats_row("X_T1", "X", 1, 59.0, 1.0, "RESAMPLE")])
    check("RESAMPLE without a second subsample -> error", "no second subsample" in err)
    _, _, err = summary([stats_row("Y_T1", "Y", 1, 70.0, 1.0, "PASS"), stats_row("Y_T1", "Y", 2, 70.0, 1.0, "PASS")])
    check("second subsample after a PASS -> error", "has a second subsample" in err)

    print("screen_summary.py: depth and IP/input rules (fail < 15M, flag < 20M, flag >= 1.2x, fail > 2x)")
    for f in os.listdir(d):
        if f.startswith("s_"):
            os.remove(os.path.join(d, f))
    M = 1000000
    rules = ["--min-fragments", str(15 * M), "--warn-fragments", str(20 * M), "--ratio-flag", "1.2", "--ratio-fail", "2",
             "--ratio-exempt-controls", "TITR_CTRL"]
    paths = [stats_row("SHALLOW_T1", "SHALLOW", 1, 90.0, 0.1, "PASS", total=15 * M - 1),
             stats_row("EDGE_T1", "EDGE", 1, 90.0, 0.1, "PASS", total=15 * M),
             stats_row("OKDEPTH_T1", "OKDEPTH", 1, 90.0, 0.1, "PASS", total=20 * M),
             stats_row("IN_T1", "IN", 1, 90.0, 0.1, "PASS", total=25 * M),
             stats_row("IPa_T1", "IPa", 1, 90.0, 0.1, "PASS", typ="IP", ab="AB", ctrl="IN", total=int(25 * M * 1.19)),
             stats_row("IPb_T1", "IPb", 1, 90.0, 0.1, "PASS", typ="IP", ab="AB", ctrl="IN", total=30 * M),
             stats_row("IPc_T1", "IPc", 1, 90.0, 0.1, "PASS", typ="IP", ab="AB", ctrl="IN", total=50 * M),
             stats_row("IPd_T1", "IPd", 1, 90.0, 0.1, "PASS", typ="IP", ab="AB", ctrl="IN", total=50 * M + 1),
             stats_row("IPe_T1", "IPe", 1, 50.0, 0.1, "FAIL", typ="IP", ab="AB", ctrl="IN", total=60 * M),
             stats_row("IPs_T1", "IPs", 1, 90.0, 0.1, "PASS", typ="IP", ab="AB", ctrl="SHALLOW", total=20 * M),
             stats_row("TITR_CTRL_T1", "TITR_CTRL", 1, 90.0, 0.1, "PASS", total=20 * M),
             stats_row("TITR_T1", "TITR", 1, 90.0, 0.1, "PASS", typ="IP", ab="AB", ctrl="TITR_CTRL", total=60 * M)]
    # library names in the summary are the run's 'library' column; controls are named by library
    runs, libs, err = summary(paths, rules)
    L = libs
    check("14,999,999 fragments -> FAIL, LOW_DEPTH, reason depth",
          L["SHALLOW"]["status"] == "FAIL" and "LOW_DEPTH" in L["SHALLOW"]["flags"] and L["SHALLOW"]["fail_reasons"] == "depth")
    check("15,000,000 fragments -> PASS with DEPTH_WARNING", L["EDGE"]["status"] == "PASS" and L["EDGE"]["flags"] == "DEPTH_WARNING")
    check("20,000,000 fragments -> PASS, no depth flag", L["OKDEPTH"]["status"] == "PASS" and L["OKDEPTH"]["flags"] == "NA")
    check("IP 1.19x input -> no ratio flag", L["IPa"]["flags"] == "NA" and L["IPa"]["ip_input_ratio"] == "1.190")
    check("IP 1.2x input -> IP_INPUT_RATIO_HIGH, still PASS", L["IPb"]["status"] == "PASS" and L["IPb"]["flags"] == "IP_INPUT_RATIO_HIGH")
    check("IP exactly 2x input -> flag only", L["IPc"]["status"] == "PASS" and L["IPc"]["flags"] == "IP_INPUT_RATIO_HIGH")
    check("IP just over 2x input -> FAIL, IP_INPUT_RATIO_FAIL",
          L["IPd"]["status"] == "FAIL" and L["IPd"]["flags"] == "IP_INPUT_RATIO_FAIL" and L["IPd"]["fail_reasons"] == "ip_input_ratio")
    check("several fail reasons are all listed", L["IPe"]["fail_reasons"] == "alignment,ip_input_ratio")
    check("input failing for depth -> its IP flagged INPUT_FAILED", "INPUT_FAILED" in L["IPs"]["flags"] and L["IPs"]["status"] == "PASS")
    check("exempt control: 3x ratio reported, no flag, PASS",
          L["TITR"]["status"] == "PASS" and L["TITR"]["flags"] == "NA" and L["TITR"]["ip_input_ratio"] == "3.000")
    check("inputs have no ratio", L["IN"]["ip_input_ratio"] == "NA")
    _, libs0, _ = summary(paths)
    check("without the depth options nothing changes (back-compatible)",
          libs0["SHALLOW"]["status"] == "PASS" and libs0["IPd"]["status"] == "PASS" and libs0["IPd"]["flags"] == "NA")

print("PASS" if not failures else "FAILED: %d" % failures)
sys.exit(1 if failures else 0)
