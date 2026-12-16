#!/usr/bin/env python3
"""Synthetic CenSat v2.1-style fixture (BED9, names 'class_n_n(secondary,...)'). Writes OUT/censat.bed, genome.sizes
and expected.tsv (feature name -> primary class, secondary classes). Usage: make_fixture.py OUT"""
import os
import sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
LONG_SEC = ",".join("COMP-subunit_RBMY_rnd-1_family-%d" % i for i in range(1, 13)) + ",HSAT5"   # list > 255 chars
F = [  # chrom, start, end, name, primary, secondary
    ("chr1", 100, 900, "gsat_1_1(GSATII)", "gsat", "GSATII"),
    ("chr1", 1000, 2000, "hor_1_1(S1C1/5/19H1L)", "hor", "S1C1/5/19H1L"),
    ("chr1", 2000, 2500, "hor_1_2(S1C1/5/19H1)", "hor", "S1C1/5/19H1"),
    ("chr1", 2600, 2700, "ct_1_1(p_arm)", "ct", "p_arm"),
    ("chr1", 2800, 2900, "hsat2_1_3", "hsat2", "NA"),
    ("chr1", 3000, 3100, "censat_1_4(SST1,HSAT4, SST1)", "censat", "SST1,HSAT4"),
    ("chrX", 100, 300, "hor_X_1(S3CXH1L)", "hor_X", "S3CXH1L"),
    ("chrX", 400, 500, "mon_X_2(SF5)", "mon", "SF5"),
    ("chrX", 600, 700, "censat_X_1(GSATII)", "censat", "GSATII"),
    ("chrX", 800, 900, "dhor_X_1(S3CXH2)", "dhor", "S3CXH2"),
    ("chrY", 100, 200, "gsat_Y_1(GSATII)", "gsat", "GSATII"),
    ("chrY", 300, 400, "hsat1B_Y_1(HSat1B)", "hsat1B_Y", "HSat1B"),
    ("chrY", 500, 3500, "censat_Y_13(%s)" % LONG_SEC, "censat_Y", LONG_SEC),
    ("chrY", 3600, 3700, "ct_Y_1", "ct_Y", "NA"),
]
with open(os.path.join(out, "censat.bed"), "w") as fh:
    for c, s, e, n, _, _ in F:
        fh.write("%s\t%d\t%d\t%s\t0\t.\t%d\t%d\t0,0,0\n" % (c, s, e, n, s, e))
with open(os.path.join(out, "genome.sizes"), "w") as fh:
    fh.write("chr1\t5000\nchrX\t5000\nchrY\t5000\n")
with open(os.path.join(out, "expected.tsv"), "w") as fh:
    for c, s, e, n, p, sec in F:
        fh.write("%s\t%d\t%d\t%s\t%s\n" % (c, s, e, p, sec))
