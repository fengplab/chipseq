#!/usr/bin/env python3
"""
Synthetic fixture for the Allo QC step (tests/allo_qc/run_test.sh). Writes, into OUTDIR:
  candidates.bam  Bowtie2-like -k output grouped by read name (R1 then R2 per candidate pair, AS/YS tags)
  allo.bam        Allo-like output (one pair per read; ZA / ZZ tags on allocated pairs)
  censat.bed      BED8 like the pipeline's BIGBED_TO_BED output (class in column 7)
  expected.tsv    the numbers the tally must reproduce at tolerance 0 and 6

Design (fragments are 300 bp; midpoint = POS0 + 150):
  1000 unique pairs outside CenSat, 500 unique pairs in hsat2
   600 pairs, 2 tied candidates: hsat2 (listed first) + outside CenSat        -> Allo picks outside (ZZ)
   300 pairs, 2 tied: hor (first) + outside, plus hsat2 6 points worse  -> Allo picks hor (ZA)
    40 pairs, 1 candidate in the hor/ct overlap                        -> 'multiple_classes'
    10 pairs with 25 tied candidates outside CenSat (Bowtie2 -k cap)          -> Allo picks the first (ZZ)
    50 pairs with an N in R2 and 20 unaligned pairs                           -> excluded, as by Allo
"""
import os
import sys

import pysam

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
hdr = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chrA", "LN": 100000}, {"SN": "chrB", "LN": 50000}]}
L = 100
SEQ = "ACGT" * 25


def pair(name, chrom, pos0, as1, as2, secondary, seq2=SEQ, tags1=(), tags2=()):
    tid = 0 if chrom == "chrA" else 1
    r1 = pysam.AlignedSegment()
    r2 = pysam.AlignedSegment()
    for r, flag, p, mp, tl, a, y in ((r1, 99, pos0, pos0 + 200, 300, as1, as2), (r2, 147, pos0 + 200, pos0, -300, as2, as1)):
        r.query_name = name
        r.flag = flag | (256 if secondary else 0)
        r.reference_id = tid
        r.reference_start = p
        r.mapping_quality = 1 if not secondary else 255
        r.cigarstring = "%dM" % L
        r.next_reference_id = tid
        r.next_reference_start = mp
        r.template_length = tl
        r.query_sequence = SEQ if r is r1 else seq2
        r.query_qualities = pysam.qualitystring_to_array("I" * L)
        r.set_tag("AS", a)
        r.set_tag("YS", y)
    for k, v in tags1:
        r1.set_tag(k, v)
    for k, v in tags2:
        r2.set_tag(k, v)
    return [r1, r2]


def unmapped(name):
    recs = []
    for flag in (77, 141):
        r = pysam.AlignedSegment()
        r.query_name = name
        r.flag = flag
        r.reference_id = -1
        r.reference_start = -1
        r.next_reference_id = -1
        r.next_reference_start = -1
        r.query_sequence = SEQ
        r.query_qualities = pysam.qualitystring_to_array("I" * L)
        recs.append(r)
    return recs


NON = 60000 - 150          # midpoint 60000: outside CenSat
HSAT = 15000 - 150         # midpoint 15000: hsat2
HOR = 32000 - 150          # midpoint 32000: hor
BOTH = 35500 - 150         # midpoint 35500: hor and ct overlap

cand = pysam.AlignmentFile(os.path.join(out, "candidates.bam"), "wb", header=hdr)
allo = pysam.AlignmentFile(os.path.join(out, "allo.bam"), "wb", header=hdr)
i = 0


def nm():
    global i
    i += 1
    return "r%05d" % i


for _ in range(1000):
    n = nm()
    for r in pair(n, "chrA", NON, -5, -5, False):
        cand.write(r)
    for r in pair(n, "chrA", NON, -5, -5, False):
        allo.write(r)
for _ in range(500):
    n = nm()
    for r in pair(n, "chrA", HSAT, -5, -5, False):
        cand.write(r)
    for r in pair(n, "chrA", HSAT, -5, -5, False):
        allo.write(r)
for _ in range(600):
    n = nm()
    for j, p in enumerate((HSAT, NON)):
        for r in pair(n, "chrA", p, -5, -5, j > 0):
            cand.write(r)
    for r in pair(n, "chrA", NON, -5, -5, True, tags1=(("ZZ", "2"),), tags2=(("ZZ", "2"),)):
        allo.write(r)
for _ in range(300):
    n = nm()
    for j, (p, a) in enumerate(((HOR, -5), (NON, -5), (HSAT, -11))):
        for r in pair(n, "chrA", p, a, -5, j > 0):
            cand.write(r)
    for r in pair(n, "chrA", HOR, -5, -5, False, tags1=(("ZA", "2"),), tags2=(("ZA", "2"),)):
        allo.write(r)
for _ in range(40):
    n = nm()
    for r in pair(n, "chrA", BOTH, -5, -5, False):
        cand.write(r)
    for r in pair(n, "chrA", BOTH, -5, -5, False):
        allo.write(r)
for _ in range(10):
    n = nm()
    for j in range(25):
        for r in pair(n, "chrB", 1000 + 1000 * j, -5, -5, j > 0):
            cand.write(r)
    for r in pair(n, "chrB", 1000, -5, -5, False, tags1=(("ZZ", "25"),), tags2=(("ZZ", "25"),)):
        allo.write(r)
for _ in range(50):
    n = nm()
    for r in pair(n, "chrA", NON, -5, -5, False, seq2="N" + SEQ[1:]):
        cand.write(r)
for _ in range(20):
    for r in unmapped(nm()):
        cand.write(r)
cand.close()
allo.close()

with open(os.path.join(out, "censat.bed"), "w") as fh:
    # column 8 holds the secondary classes (comma-separated, NA = none), as written by FEATURES_TO_BED/BIGBED_TO_BED;
    # it differs from column 7, so reading the wrong column fails
    fh.write("chrA\t10000\t20000\thsat2_1(SA,SB)\t0\t.\thsat2\tSA,SB\n")
    fh.write("chrA\t30000\t40000\thor_1(S1H1L)\t0\t.\thor\tS1H1L\n")
    fh.write("chrA\t35000\t36000\tct_1\t0\t.\tct\tNA\n")

N = 1000 + 500 + 600 + 300 + 40 + 10
with open(os.path.join(out, "expected.tsv"), "w") as fh:
    fh.write("tolerance\tlevel\tcensat_class\tcolumn\tvalue\n")
    rows = [
        (0, "hsat2", "unique_pairs", 500), (0, "hsat2", "pct_lower_unique_only", 100 * 500 / N),
        (0, "hsat2", "pct_upper", 100 * 1100 / N), (0, "hsat2", "pct_expected_random", 100 * 800 / N),
        (0, "hsat2", "pct_first_listed", 100 * 1100 / N), (0, "hsat2", "pct_allo", 100 * 500 / N),
        (0, "hor", "pct_expected_random", 100 * 150 / N), (0, "hor", "pct_upper", 100 * 300 / N),
        (0, "hor", "pct_allo", 100 * 300 / N), (0, "multiple_classes", "unique_pairs", 40),
        (0, "hsat2", "multi_pct_expected_random", 100 * 300 / 910), (0, "hsat2", "multi_pct_allo", 0.0),
        (0, "any_CenSat", "pct_allo", 100 * 840 / N),
        (6, "hsat2", "pct_expected_random", 100 * (500 + 300 + 100) / N), (6, "hsat2", "pct_upper", 100 * 1400 / N),
        (6, "hor", "pct_expected_random", 100 * 100 / N),
        # any_CenSat upper bound counts each multi-mapped pair once: at t=6 the 300 hor/outside pairs also have an
        # hsat2 candidate, and must not be counted twice (540 unique in CenSat + 600 + 300)
        (6, "any_CenSat", "pct_upper", 100 * 1440 / N), (0, "any_CenSat", "pct_upper", 100 * 1440 / N),
    ]
    sec_rows = [
        # SA and SB: every hsat2 fragment (the hsat2 feature carries both)
        (0, "SA", "unique_pairs", 500), (0, "SA", "pct_expected_random", 100 * 800 / N),
        (0, "SA", "pct_upper", 100 * 1100 / N), (0, "SA", "pct_allo", 100 * 500 / N),
        (0, "SB", "pct_first_listed", 100 * 1100 / N), (6, "SB", "pct_upper", 100 * 1400 / N),
        # S1H1L: the hor feature, including the 40 midpoints in the hor/ct overlap (secondaries are a union there)
        (0, "S1H1L", "unique_pairs", 40), (0, "S1H1L", "pct_expected_random", 100 * (150 + 40) / N),
        (0, "S1H1L", "pct_upper", 100 * (300 + 40) / N), (0, "S1H1L", "pct_allo", 100 * (300 + 40) / N),
        (0, "S1H1L", "allo_pairs_ZZ", 0),
        # no CenSat midpoint is in a feature without a secondary class only (ct overlaps hor everywhere it is hit)
        (0, "no_secondary", "unique_pairs", 0), (0, "no_secondary", "pct_allo", 0.0),
    ]
    for t, c, col, v in rows:
        fh.write("%d\tprimary\t%s\t%s\t%.6g\n" % (t, c, col, v))
    for t, c, col, v in sec_rows:
        fh.write("%d\tsecondary\t%s\t%s\t%.6g\n" % (t, c, col, v))
print("fixture: %d kept read pairs" % N)
