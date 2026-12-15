#!/usr/bin/env python3
"""
Synthetic fixture for tests/censat_blacklist/run_test.sh (CENSAT_BLACKLIST -> GENOME_BLACKLIST_REGIONS ->
GENOME_INCLUDE_FASTA). All coordinates BED, 0-based half-open.

genome.fa : chrA 20,000 bp, chrB 10,000, chrM 1,000, VIR 2,000 (viral; not in host.fa)
censat.bed: BED8 like BIGBED_TO_BED output (class in column 7)
blacklist.bed: the user's --blacklist
With --censat_blacklist_classes 'rDNA,HSAT*' (pad 0):
  CenSat selected  chrA 1000-4000 (rDNA 1000-3000 + hsat2 3000-4000, touching -> one interval), chrA 8000-9000 (hsat3),
                   chrB 9500-10000 (hsat1A)                                    = 4,500 bp
  blacklist file   chrA 3500-5000, chrB 5000-5100                              = 1,600 bp, overlap 500 bp
  combined         5,600 bp; include regions (chrM, VIR excluded) = 30,000 - 5,600 = 24,400 bp in 5 regions
With pad 100: CenSat 900-4100, 7900-9100, chrB 9400-10000 (clipped at the end) = 5,000 bp
"""
import os
import random
import sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
random.seed(5)
seqs = {n: "".join(random.choice("ACGT") for _ in range(L)) for n, L in (("chrA", 20000), ("chrB", 10000), ("chrM", 1000), ("VIR", 2000))}


def fa(path, names):
    with open(path, "w") as fh:
        for n in names:
            fh.write(">%s\n" % n)
            for i in range(0, len(seqs[n]), 60):
                fh.write(seqs[n][i:i + 60] + "\n")


fa(os.path.join(out, "genome.fa"), ["chrA", "chrB", "chrM", "VIR"])
fa(os.path.join(out, "host.fa"), ["chrA", "chrB", "chrM"])
with open(os.path.join(out, "genome.sizes"), "w") as fh:
    for n in ("chrA", "chrB", "chrM", "VIR"):
        fh.write("%s\t%d\n" % (n, len(seqs[n])))
rows = [("chrA", 1000, 3000, "rDNA"), ("chrA", 3000, 4000, "hsat2"), ("chrA", 8000, 9000, "hsat3"),
        ("chrB", 9500, 10000, "hsat1A"), ("chrB", 100, 200, "active_hor"), ("chrA", 15000, 16000, "ct")]
with open(os.path.join(out, "censat.bed"), "w") as fh:
    for i, (c, s, e, k) in enumerate(rows):
        fh.write("%s\t%d\t%d\t%s_%d\t0\t.\t%s\t%s\n" % (c, s, e, k, i, k, k))
with open(os.path.join(out, "blacklist.bed"), "w") as fh:
    fh.write("track name=test\nchrA\t3500\t5000\nchrB\t5000\t5100\n")
with open(os.path.join(out, "exclude_contigs.txt"), "w") as fh:
    fh.write("chrM\nVIR\n")
# expected include-region sequence (for comparing the FASTA)
incl = [("chrA", 0, 1000), ("chrA", 5000, 8000), ("chrA", 9000, 20000), ("chrB", 0, 5000), ("chrB", 5100, 9500)]
with open(os.path.join(out, "expected_include.fa"), "w") as fh:
    for c, s, e in incl:
        fh.write(">%s:%d-%d\n%s\n" % (c, s, e, seqs[c][s:e]))
