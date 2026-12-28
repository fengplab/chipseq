#!/usr/bin/env python3
"""Alignment-rate screen: statistics and decision for one subsample of one sequencing run.

Aligned fragments = read pairs aligned concordantly (Bowtie2 'aligned concordantly exactly 1 time' + '>1 times'),
i.e. proper pairs; for single-end runs, reads aligned at least once. The rate is taken over the fragments given to
Bowtie2, i.e. after trimming.

Standard error (no finite-population correction): SE = sqrt(p (1 - p) / n), n = fragments after trimming.

Decision (attempt 1): PASS if rate >= threshold; RESAMPLE if rate < threshold and threshold - rate < z * SE;
otherwise FAIL. Attempt 2: PASS or FAIL.

Aligned fragments are split by the contig of their primary alignment (first mate of proper pairs, or the read):
viral contigs (--viral), other excluded contigs such as chrM (--excluded, minus viral), and the rest (host).
"""
import argparse
import math
import re
import sys

PE_TOTAL = re.compile(r"^\s*(\d+) reads; of these:")
PE_PAIRED = re.compile(r"^\s*(\d+) \([\d.]+%\) were paired; of these:")
PE_CONC = re.compile(r"^\s*(\d+) \([\d.]+%\) aligned concordantly (exactly 1 time|>1 times)\s*$")
SE_UNPAIRED = re.compile(r"^\s*(\d+) \([\d.]+%\) were unpaired; of these:")
SE_ALIGNED = re.compile(r"^\s*(\d+) \([\d.]+%\) aligned (exactly 1 time|>1 times)\s*$")


def die(msg):
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(1)


def parse_bowtie2_log(path, single_end):
    total = paired = unpaired = None
    conc = aligned = 0
    seen = False
    with open(path) as fh:
        for line in fh:
            m = PE_TOTAL.match(line)
            if m:
                total = int(m.group(1))
                continue
            m = PE_PAIRED.match(line)
            if m:
                paired = int(m.group(1))
                continue
            m = SE_UNPAIRED.match(line)
            if m and unpaired is None:
                unpaired = int(m.group(1))
                continue
            m = PE_CONC.match(line)
            if m:
                conc += int(m.group(1))
                seen = True
                continue
            m = SE_ALIGNED.match(line)
            if m and single_end:
                aligned += int(m.group(1))
                seen = True
    if total is None:
        die("%s: no 'reads; of these:' line - not a Bowtie2 log?" % path)
    if single_end:
        if unpaired is None:
            die("%s: single-end run but no 'were unpaired' line" % path)
        return total, aligned
    if paired is None:
        die("%s: paired-end run but no 'were paired' line" % path)
    if not seen and total > 0:
        die("%s: no 'aligned concordantly' lines" % path)
    return paired, conc


def read_names(path, has_header=False):
    names = set()
    if not path:
        return names
    with open(path) as fh:
        for i, line in enumerate(fh):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if has_header and i == 0 and f[0].lower() in ("name", "contig", "chrom"):
                continue
            names.add(f[0])
    return names


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--library", required=True)
    ap.add_argument("--antibody", default="")
    ap.add_argument("--control", default="")
    ap.add_argument("--single-end", action="store_true")
    ap.add_argument("--attempt", type=int, choices=(1, 2), required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--requested", type=int, required=True, help="fragments requested per subsample")
    ap.add_argument("--subsample", required=True, help="counts TSV from SCREEN_SUBSAMPLE")
    ap.add_argument("--bowtie2-log", required=True)
    ap.add_argument("--contig-counts", required=True, help="contig<TAB>aligned fragments (primary alignment)")
    ap.add_argument("--viral", default=None, help="viral_contigs.tsv (name, length, description)")
    ap.add_argument("--excluded", default=None, help="excluded_contigs.txt (name, length): viral + --exclude_contigs")
    ap.add_argument("--threshold", type=float, required=True, help="minimum % aligned")
    ap.add_argument("--z", type=float, required=True, help="re-sample a failing run within z * SE of the threshold")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    with open(a.subsample) as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    sub = dict(zip(rows[0], rows[1]))
    total = int(sub["total_fragments"])
    sampled = int(sub["sampled_fragments"])

    n, k = parse_bowtie2_log(a.bowtie2_log, a.single_end)
    if n > sampled:
        die("Bowtie2 saw %d fragments but only %d were sampled" % (n, sampled))

    viral = read_names(a.viral, has_header=True)
    excluded = read_names(a.excluded, has_header=True) - viral
    by_cat = {"host": 0, "viral": 0, "excluded": 0}
    with open(a.contig_counts) as fh:
        for line in fh:
            if not line.strip():
                continue
            contig, cnt = line.rstrip("\n").split("\t")
            cat = "viral" if contig in viral else ("excluded" if contig in excluded else "host")
            by_cat[cat] += int(cnt)
    if sum(by_cat.values()) != k:
        die("%d aligned fragments by contig but %d in the Bowtie2 log (%s)" % (sum(by_cat.values()), k, a.run_id))

    if n > 0:
        p = k / n
        se = math.sqrt(p * (1 - p) / n)
        pct, se_pct = 100.0 * p, 100.0 * se
    else:
        pct, se_pct = 0.0, float("nan")
    t = a.threshold
    if pct >= t:
        decision = "PASS"
    elif a.attempt == 1 and n > 0 and (t - pct) < a.z * se_pct:
        decision = "RESAMPLE"
    else:
        decision = "FAIL"

    def share(x):
        return "%.4f" % (100.0 * x / n) if n else "NA"

    cols = [("run_id", a.run_id), ("library", a.library),
            ("type", "IP" if a.antibody else "input"), ("antibody", a.antibody or "NA"),
            ("control", a.control or "NA"), ("layout", "single" if a.single_end else "paired"),
            ("attempt", a.attempt), ("seed", a.seed), ("requested_fragments", a.requested),
            ("total_fragments", total), ("sampled_fragments", sampled), ("fragments_after_trim", n),
            ("aligned_fragments", k), ("pct_aligned", "%.4f" % pct),
            ("se_pct", "NA" if math.isnan(se_pct) else "%.4f" % se_pct),
            ("pct_host", share(by_cat["host"])), ("pct_viral", share(by_cat["viral"])),
            ("pct_excluded_contigs", share(by_cat["excluded"])),
            ("threshold_pct", "%g" % t), ("z", "%g" % a.z), ("decision", decision)]
    with open(a.out, "w") as fh:
        fh.write("\t".join(c for c, _ in cols) + "\n")
        fh.write("\t".join(str(v) for _, v in cols) + "\n")
    sys.stderr.write("%s attempt %d: %d/%d fragments aligned (%.2f%% +/- %s SE) -> %s\n"
                     % (a.run_id, a.attempt, k, n, pct, cols[14][1], decision))


if __name__ == "__main__":
    main()
