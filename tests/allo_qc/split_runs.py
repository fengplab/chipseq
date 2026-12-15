#!/usr/bin/env python3
"""Split the fixture BAMs into two sequencing runs (alternate read names), keeping each read's records together."""
import sys
import pysam

src, out = sys.argv[1], sys.argv[2]
for name in ("candidates", "allo"):
    inp = pysam.AlignmentFile("%s/%s.bam" % (src, name), "rb", check_sq=False)
    outs = [pysam.AlignmentFile("%s/S1_REP1_T%d.%s.bam" % (out, i + 1, name), "wb", template=inp) for i in range(2)]
    for r in inp:
        outs[int(r.query_name[1:]) % 2].write(r)
    for o in outs:
        o.close()
