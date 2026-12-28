#!/usr/bin/env python3
"""Summarise BLAST hits of unaligned screen reads for one sequencing run.

Each query read is assigned to the organism(s) of its best hit (highest bit score). If its top-scoring hits name
more than one organism, it is counted as 'ambiguous'. Reads with no hit are counted as 'no_hit'.
Output: one row per organism (plus no_hit / ambiguous), with reads and % of queried reads, sorted by reads.
BLAST columns expected (-outfmt): qseqid sseqid pident length evalue bitscore staxids sscinames sskingdoms stitle
"""
import argparse
import sys
from collections import Counter, defaultdict


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--library", required=True)
    ap.add_argument("--queries", required=True, help="FASTA of the queried reads")
    ap.add_argument("--blast", required=True, help="BLAST tabular output")
    ap.add_argument("--top", type=int, default=10, help="organisms to report (default 10)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    queries = []
    with open(a.queries) as fh:
        for line in fh:
            if line.startswith(">"):
                queries.append(line[1:].split()[0])
    if not queries:
        sys.stderr.write("ERROR: no query reads in %s\n" % a.queries)
        sys.exit(1)
    qset = set(queries)

    best = {}
    orgs = defaultdict(set)
    kingdom = {}
    with open(a.blast) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                sys.stderr.write("ERROR: BLAST line with %d columns, expected >= 9\n" % len(f))
                sys.exit(1)
            q, bits, taxids, names, kings = f[0], float(f[5]), f[6], f[7], f[8]
            if names.strip() in ("", "N/A"):
                # no organism name (taxdb missing or taxid unknown): fall back to the taxonomy id(s)
                names = ";".join("taxid:" + t for t in taxids.split(";") if t and t != "N/A") or "unknown_taxon"
            if q not in qset:
                sys.stderr.write("ERROR: BLAST hit for unknown query %s\n" % q)
                sys.exit(1)
            if q not in best or bits > best[q]:
                best[q] = bits
                orgs[q] = set()
            if bits == best[q]:
                for n in names.split(";"):
                    n = n.strip() or "N/A"
                    orgs[q].add(n)
                    kingdom.setdefault(n, kings.split(";")[0] or "N/A")

    counts = Counter()
    for q in queries:
        if q not in best:
            counts["no_hit"] += 1
        elif len(orgs[q]) == 1:
            counts[next(iter(orgs[q]))] += 1
        else:
            counts["ambiguous"] += 1
    n = len(queries)
    special = [k for k in ("no_hit", "ambiguous") if counts.get(k)]
    ranked = [o for o, _ in counts.most_common() if o not in ("no_hit", "ambiguous")]
    shown = ranked[:a.top]
    other = sum(counts[o] for o in ranked[a.top:])
    with open(a.out, "w") as fh:
        fh.write("library\trun_id\treads_queried\treads_with_hit\trank\torganism\tsuperkingdom\treads\tpct_of_queried\n")
        with_hit = n - counts.get("no_hit", 0)
        rows = [(o, kingdom.get(o, "N/A"), counts[o]) for o in shown]
        if other:
            rows.append(("other_organisms", "NA", other))
        rows += [(s, "NA", counts[s]) for s in special]
        for i, (o, k, c) in enumerate(rows, 1):
            fh.write("%s\t%s\t%d\t%d\t%d\t%s\t%s\t%d\t%.2f\n" % (a.library, a.run_id, n, with_hit, i, o, k, c, 100.0 * c / n))
    sys.stderr.write("%s: %d reads queried, %d with a hit; top: %s\n"
                     % (a.run_id, n, n - counts.get("no_hit", 0), ", ".join("%s (%d)" % (o, counts[o]) for o in shown[:3]) or "none"))


if __name__ == "__main__":
    main()
