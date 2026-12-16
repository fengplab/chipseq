#!/usr/bin/env python3
"""Synthetic CenSat v2.1-style fixture (BED9, names 'class_n_n(secondary,...)') covering the class map and every
secondary-class rule in assets/censat_secondary_rules.tsv. Writes OUT/censat.bed, genome.sizes and expected.tsv
(chrom, start, end, primary class, secondary classes after the rules). Usage: make_fixture.py OUT"""
import os
import sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
LONG_SEC = ",".join("COMP-subunit_RBMY_rnd-1_family-%d" % i for i in range(1, 13)) + ",HSAT5"   # list > 255 chars
LONG_OUT = LONG_SEC.replace("HSAT5", "HSat5")
F = [  # chrom, start, end, name, primary, secondary after the rules
    ("chr1", 100, 900, "gsat_1_1(GSATII)", "gsat", "GSATII"),
    ("chr1", 1000, 2000, "hor_1_1(S1C1/5/19H1L)", "hor", "S1C1/5/19H1L"),               # '/' is not split
    ("chr1", 2000, 2500, "hor_1_2(S3C1H2-A,B,C)", "hor", "S3C1H2-A,S3C1H2-B,S3C1H2-C"),  # continue
    ("chr1", 2500, 2550, "hor_1_3(S3C1H2,D)", "hor", "S3C1H2,S3C1H2-D"),                # continue, no suffix yet
    ("chr1", 2550, 2600, "hor_1_4(A)", "hor", "horA"),                                  # fragment without base
    ("chr1", 2600, 2700, "ct_1_1(p_arm)", "ct", "p_arm"),
    ("chr1", 2800, 2900, "hsat2_1_3", "hsat2", "NA"),
    ("chr1", 3000, 3100, "censat_1_4(SST1,HSAT4, SST1)", "censat", "SST1,HSAT4"),
    ("chr1", 3100, 3200, "censat_1_5(rnd-6_family-13719,20)", "censat", "rnd-6_family-13719,rnd-6_family-13720"),
    ("chr1", 3200, 3300, "censat_1_6(5S)", "censat", "5SrDNA"),
    ("chr1", 3300, 3400, "censat_1_7(ACRO_Composite)", "censat", "ACRO_composite"),
    ("chr1", 3400, 3500, "hsat3_1_1(B)", "hsat3", "HSat3B"),
    ("chr1", 3500, 3600, "hsat2_1_4(A1,B)", "hsat2", "HSat2A1,HSat2B"),
    ("chr1", 3600, 3700, "hsat3_1_2(Unknown)", "hsat3", "NA"),
    ("chr1", 3700, 3800, "gsat_1_2(TAR/GSATII)", "gsat", "GSATII/TAR"),
    ("chr1", 3800, 3900, "gsat_1_3(GSATII/TAR1)", "gsat", "GSATII/TAR1"),
    ("chr1", 3900, 4000, "gsat_1_4(GSATX;GSATII)", "gsat", "GSATX,GSATII"),
    ("chr1", 4000, 4100, "bsat_1_1(no_beta)", "bsat", "LSAU_BSR_only"),
    ("chr1", 4100, 4200, "dhor_1_1(SF02)", "dhor", "SF2"),
    ("chr1", 4200, 4300, "dhor_1_2(S01CMH1d)", "dhor", "S1CMH1d"),
    ("chr1", 4300, 4400, "hor_1_5(S1CMH3d)", "hor", "S1CMH3d"),                         # 'd' kept under hor
    ("chr1", 4400, 4500, "censat_1_8(20)", "censat", "censat20"),                       # numeric-only artifact
    ("chr1", 4500, 4600, "hor_1_6(S01/1C3H1L)", "hor", "S1C3H1L"),                      # SF01/SF1 compatibility name
    ("chrX", 100, 300, "hor_X_1(S3CXH1L)", "hor_X", "S3CXH1L"),
    ("chrX", 400, 500, "mon_X_2(SF5)", "mon", "SF5"),
    ("chrX", 600, 700, "censat_X_1(GSATII)", "censat", "GSATII"),
    ("chrX", 800, 900, "dhor_X_1(S3CXH2)", "dhor", "S3CXH2"),
    ("chrY", 100, 200, "gsat_Y_1(GSATII)", "gsat", "GSATII"),
    ("chrY", 300, 400, "hsat1B_Y_1(HSat1B)", "hsat1B_Y", "HSat1B"),
    ("chrY", 400, 450, "hsat3_Y_1(A4)", "hsat3_Y", "HSat3A4"),                          # Y twin shares the label
    ("chrY", 450, 480, "hor_Y_1(E)", "hor_Y", "horE"),                                  # twin prefix = hor
    ("chrY", 480, 500, "censat_Y_2(TAR1,COMP-subunit_5SRNA_rnd-6_family-13719)", "censat_Y",
     "TAR,COMP-subunit_5SRNA_rnd-6_family-13719"),
    ("chrY", 500, 3500, "censat_Y_13(%s)" % LONG_SEC, "censat_Y", LONG_OUT),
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
# BED6+2 as written by the previous pipeline version: class = raw class, family = full name
with open(os.path.join(out, "censat_old.bed"), "w") as fh:
    for c, s, e, n, _, _ in sorted(F, key=lambda r: (r[0], r[1])):
        raw = n.split("(")[0]
        while raw and raw.rsplit("_", 1)[-1].isdigit():
            raw = raw.rsplit("_", 1)[0]
        fh.write("%s\t%d\t%d\t%s\t0\t.\t%s\t%s\n" % (c, s, e, n[:255], raw, n))
