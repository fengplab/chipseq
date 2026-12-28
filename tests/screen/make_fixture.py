#!/usr/bin/env python3
"""Synthetic fixture for the alignment screen test (no real data).

Genome: chr1 (60 kb) and chrM (6 kb) as host, vir1 (10 kb) as the viral genome, combined as the main workflow does.
Runs (75 bp reads, 4,000 fragments each; aligned fragments are error-free genome fragments, the rest random sequence
or, for the BLAST check, sequence from 'contamA' - a contaminant that is not in the genome):

  library        layout  runs  aligned fraction            expected
  INPUT_A_REP1   paired  2     0.90 (T1), 0.80 (T2)        PASS
  IP_A_REP1      paired  1     0.95                        PASS (input INPUT_A_REP1 passes)
  INPUT_B_REP1   paired  1     0.30, rest = contamA        FAIL, no re-sample (far below 60%)
  IP_B_REP1      paired  1     0.90                        PASS, flagged INPUT_FAILED
  BORDER_REP1    paired  1     0.585                       fails within 2.576 SE -> re-sampled, fails again
  SE_INPUT_REP1  single  1     0.80                        PASS (single-end rate)
  BORDER_P_REP1  paired  1     0.601                       first subsample fails narrowly, second passes

Of the aligned fragments, 10% come from vir1 and 5% from chrM in every run.
Writes OUT/genome.fa, contamA.fa, viral_contigs.tsv, excluded_contigs.txt, samplesheet.csv, truth.tsv, reads/*.
"""
import gzip
import os
import random
import sys

out = os.path.abspath(sys.argv[1])
# BORDER_P: with this fraction, seed 1 draws 1,196/2,000 aligned pairs (59.8%: fails within 2.576 SE) and seed 2
# draws 1,206/2,000 (60.3%: passes) -> PASS_ON_RESAMPLE. Checked by aligning the whole run; see run_test.sh.
FRAC_P = 0.601
os.makedirs(os.path.join(out, "reads"), exist_ok=True)
rng = random.Random(20261228)
L = 75
N = 4000


def rand_seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


genome = {"chr1": rand_seq(60000), "chrM": rand_seq(6000), "vir1": rand_seq(10000)}
contam = rand_seq(5000)
with open(os.path.join(out, "genome.fa"), "w") as fh:
    for k, v in genome.items():
        fh.write(">%s\n%s\n" % (k, "\n".join(v[i:i + 80] for i in range(0, len(v), 80))))
with open(os.path.join(out, "contamA.fa"), "w") as fh:
    fh.write(">contamA\n%s\n" % contam)
with open(os.path.join(out, "viral_contigs.tsv"), "w") as fh:
    fh.write("vir1\t10000\tsynthetic virus\n")
with open(os.path.join(out, "excluded_contigs.txt"), "w") as fh:
    fh.write("vir1\t10000\nchrM\t6000\n")


def fragment(src):
    flen = rng.randint(180, 300)
    s = rng.randint(0, len(src) - flen)
    f = src[s:s + flen]
    return f[:L], rc(f)[:L]


def write_run(name, frac, single, junk="random"):
    q = "I" * L
    f1 = gzip.open(os.path.join(out, "reads", name + "_R1.fastq.gz"), "wt")
    f2 = None if single else gzip.open(os.path.join(out, "reads", name + "_R2.fastq.gz"), "wt")
    n_al = int(round(frac * N))
    order = [True] * n_al + [False] * (N - n_al)
    rng.shuffle(order)
    for i, al in enumerate(order):
        if al:
            u = rng.random()
            src = genome["vir1"] if u < 0.10 else (genome["chrM"] if u < 0.15 else genome["chr1"])
            r1, r2 = fragment(src)
        elif junk == "contamA":
            r1, r2 = fragment(contam)
        else:
            r1, r2 = rand_seq(L), rand_seq(L)
        f1.write("@%s:%d/1\n%s\n+\n%s\n" % (name, i, r1, q))
        if f2:
            f2.write("@%s:%d/2\n%s\n+\n%s\n" % (name, i, r2, q))
    f1.close()
    if f2:
        f2.close()
    return n_al


runs = [  # sample, replicate, run name, aligned fraction, single, antibody, control, junk
    ("INPUT_A", 1, "inputA_t1", 0.90, False, "", "", "random"),
    ("INPUT_A", 1, "inputA_t2", 0.80, False, "", "", "random"),
    ("IP_A", 1, "ipA", 0.95, False, "AB", "INPUT_A", "random"),
    ("INPUT_B", 1, "inputB", 0.30, False, "", "", "contamA"),
    ("IP_B", 1, "ipB", 0.90, False, "AB", "INPUT_B", "random"),
    ("BORDER", 1, "border", 0.585, False, "", "", "random"),
    ("SE_INPUT", 1, "seinput", 0.80, True, "", "", "random"),
    ("BORDER_P", 1, "borderp", FRAC_P, False, "", "", "random"),
]
with open(os.path.join(out, "samplesheet.csv"), "w") as ss, open(os.path.join(out, "truth.tsv"), "w") as tr:
    ss.write("sample,fastq_1,fastq_2,replicate,antibody,control,control_replicate\n")
    tr.write("run\tsample\taligned_fraction\n")
    for sample, rep, name, frac, single, ab, ctrl, junk in runs:
        write_run(name, frac, single, junk)
        r1 = os.path.join(out, "reads", name + "_R1.fastq.gz")
        r2 = "" if single else os.path.join(out, "reads", name + "_R2.fastq.gz")
        ss.write("%s,%s,%s,%d,%s,%s,%s\n" % (sample, r1, r2, rep, ab, ctrl, "1" if ctrl else ""))
        tr.write("%s\t%s\t%.3f\n" % (name, sample, frac))
