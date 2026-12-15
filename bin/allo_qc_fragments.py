#!/usr/bin/env python3
"""
Allo QC, step 1: turn read-pair alignments into fragment midpoints (one BED line per candidate pair).

Two modes:
  candidates  input = Bowtie2 -k output grouped by read name (samtools collate, the BAM Allo reads). Every concordant
              candidate pair of a read becomes one line, in file order (the order Allo sees them). Name column =
              <run>:<group>:<candidate>, score column = pair alignment score (AS + YS, Bowtie2 end-to-end).
              Read pairs excluded exactly as Allo 1.2.0 excludes them (no aligned pair; an 'N' in either read) are
              counted, not written.
  allo        input = Allo's output BAM. One line per R1 record that Allo kept; strand column = 'U' (no Allo tag:
              placed as unique), 'A' (ZA tag: allocated with read-count / CNN weights) or 'Z' (ZZ tag: allocated in a
              region with no nearby reads).

Coordinates: pysam reference_start is 0-based (SAM POS - 1) and reference_end is 0-based exclusive. The fragment is
[left end of the pair, right end of the pair) from the signed TLEN; its midpoint m = (start + end) // 2 is written as
the 0-based half-open BED interval [m, m + 1).
Streams the BAM; memory holds one read group at a time.
"""
import argparse
import gzip
import os
import sys

import pysam


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def fragment(r):
    """(chrom, midpoint0) of a concordant pair from its R1 record, or None."""
    if r.is_unmapped or r.mate_is_unmapped or r.reference_id != r.next_reference_id or r.template_length == 0:
        return None
    tlen = r.template_length
    if tlen > 0:                       # leftmost mate: fragment starts at this read
        start = r.reference_start
        end = start + tlen
    else:                              # rightmost mate: fragment ends at this read's end
        end = r.reference_end
        start = end + tlen
    if start < 0 or end <= start:
        return None
    return r.reference_name, (start + end) // 2


def run_candidates(bam, out, run_id, counts):
    group = None
    recs = []
    gidx = 0

    def flush():
        nonlocal gidx
        if group is None:
            return
        counts["read_pairs"] += 1
        if any(x[2] for x in recs):
            counts["excluded_with_N"] += 1
            return
        cands = [x for x in recs if x[0] is not None]
        if not cands:
            counts["excluded_no_pair_alignment"] += 1
            return
        gidx += 1
        counts["read_pairs_kept"] += 1
        counts["candidate_pairs"] += len(cands)
        for ci, (frag, score, _) in enumerate(cands):
            out.write("%s\t%d\t%d\t%s:%d:%d\t%d\t.\n" % (frag[0], frag[1], frag[1] + 1, run_id, gidx, ci, score))

    for r in bam:
        if r.query_name != group:
            flush()
            group = r.query_name
            recs = []
        seq = r.query_sequence
        has_n = seq is not None and "N" in seq.upper()
        if not r.is_read1:
            if has_n:
                recs.append((None, 0, True))       # an N in R2 excludes the pair, as in Allo
            continue
        counts["r1_records"] += 1
        frag = fragment(r) if r.is_paired else None
        score = None
        if frag is not None:
            if r.has_tag("AS") and r.has_tag("YS"):
                score = r.get_tag("AS") + r.get_tag("YS")
            else:
                counts["r1_without_AS_YS"] += 1
                frag = None
        recs.append((frag, score, has_n))
    flush()
    if counts["r1_records"] == 0:
        die("no R1 records: the input must be paired-end Bowtie2 output")
    if counts["r1_without_AS_YS"] > 0 and counts["read_pairs_kept"] == 0:
        die("no candidate pair has AS and YS tags: is this Bowtie2 paired-end output?")


def run_allo(bam, out, run_id, counts):
    for r in bam:
        if not r.is_read1 or r.is_unmapped:
            continue
        tag = "A" if r.has_tag("ZA") else ("Z" if r.has_tag("ZZ") else "U")
        if r.is_secondary and tag == "U":
            counts["secondary_without_allo_tag"] += 1
            continue
        frag = fragment(r)
        if frag is None:
            counts["r1_not_concordant"] += 1
            continue
        counts["allo_pairs"] += 1
        counts["allo_pairs_" + tag] += 1
        out.write("%s\t%d\t%d\t%s:%d\t0\t%s\n" % (frag[0], frag[1], frag[1] + 1, run_id, counts["allo_pairs"], tag))
    if counts["allo_pairs"] == 0:
        die("no read pairs in the Allo output")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=["candidates", "allo"], required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--run-id", required=True, help="sequencing-run id (kept in candidate names)")
    ap.add_argument("--out", required=True, help="output BED (.gz)")
    ap.add_argument("--counts", required=True, help="output counts TSV")
    a = ap.parse_args()
    if ":" in a.run_id:
        die("--run-id must not contain ':'")

    keys = (["read_pairs", "read_pairs_kept", "excluded_with_N", "excluded_no_pair_alignment", "candidate_pairs",
             "r1_records", "r1_without_AS_YS"] if a.mode == "candidates" else
            ["allo_pairs", "allo_pairs_U", "allo_pairs_A", "allo_pairs_Z", "r1_not_concordant",
             "secondary_without_allo_tag"])
    counts = dict.fromkeys(keys, 0)
    tmp = a.out + ".tmp"
    with pysam.AlignmentFile(a.bam, "rb", check_sq=False) as bam, gzip.open(tmp, "wt", compresslevel=3) as out:
        if a.mode == "candidates":
            run_candidates(bam, out, a.run_id, counts)
        else:
            run_allo(bam, out, a.run_id, counts)
    os.replace(tmp, a.out)
    with open(a.counts, "w") as fh:
        fh.write("run\tmode\tmetric\tvalue\n")
        for k in keys:
            fh.write("%s\t%s\t%s\t%d\n" % (a.run_id, a.mode, k, counts[k]))
    sys.stderr.write("%s %s: %s\n" % (a.run_id, a.mode, ", ".join("%s=%d" % (k, counts[k]) for k in keys)))


if __name__ == "__main__":
    main()
