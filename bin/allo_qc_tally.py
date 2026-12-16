#!/usr/bin/env python3
"""
Allo QC, step 3: CenSat class percentages of read pairs under several allocation schemes, per library.

Inputs (from steps 1-2): candidate fragment midpoints and Allo's fragment midpoints, each labelled with the CenSat
feature they fall in (bedtools intersect -loj; one or more lines per midpoint), plus step 1's count tables.

For each score tolerance t (alignment-score points below the read pair's best summed AS), a read pair's candidates are
those with score >= best - t. One candidate -> the pair is unique at t; more -> multi-mapped at t. Allo 1.2.0 keeps
only exact ties (t = 0), so only t = 0 has the same multi-mapped read set as Allo.

Schemes reported per class (as % of all kept read pairs, and for multi-mapped pairs as % of multi-mapped pairs):
  lower        no multi-mapped pair placed in the class (unique pairs only)
  upper        every multi-mapped pair with any candidate in the class placed there
  expected     uniform random placement, exact expectation (sum over pairs of the class's share of candidates)
  random       uniform random placement repeated n times; mean and central CI% percentile interval of the n values.
               Pairs with the same candidate-class make-up are drawn together as one multinomial draw, which has
               exactly the distribution of drawing each pair separately. The interval covers allocation variability
               only (not sampling or biological variability).
  first_listed each multi-mapped pair placed at its first listed candidate (the input order Allo reads)
  allo         Allo's own placement (all tolerances show the same Allo values; compare at t = 0)
Fragment classes are taken at the fragment midpoint. Midpoints outside every CenSat feature are 'non_CenSat';
midpoints in two features of different classes are 'multiple_classes'. 'any_CenSat' = all CenSat classes together.

Levels (last column 'level'):
  primary    the CenSat primary class (BED column --class-col). The primary rows (without any_CenSat) add up to 100%.
  secondary  each CenSat secondary class (comma-separated in BED column --secondary-col; 'NA' = none). A midpoint
             counts toward every secondary class of every feature it falls in, so secondary rows are multi-label and
             do not add up to 100%. 'no_secondary' = midpoints in CenSat features that have no secondary class.
A read pair's placement is drawn once per replicate over (primary class, secondary classes) categories, so the primary
and secondary rows of one replicate come from the same draw.
"""
import argparse
import gzip
import os
import sys
from collections import Counter, defaultdict

import numpy as np

NON = "non_CenSat"
MULTI = "multiple_classes"
ANY = "any_CenSat"
NO_SEC = "no_secondary"
NON_CAT = (NON, ())


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def label_of(fields, bed_class_col, bed_sec_col):
    """(primary class, secondary classes) of one labelled line.

    Labelled line = 6 midpoint columns + the CenSat BED's columns, so CenSat column c (1-based) is fields[5 + c].
    -loj: no overlap -> the feature columns are '.' (chrom) and -1 (start)."""
    if fields[6] == "." and fields[7] == "-1":
        return NON_CAT
    sec = ()
    if bed_sec_col:
        if 5 + bed_sec_col >= len(fields):
            die("the CenSat BED has no column %d for secondary classes (use --secondary-col 0 to skip them)" % bed_sec_col)
        v = fields[5 + bed_sec_col]
        if v not in ("", ".", "NA"):
            sec = tuple(sorted({t for t in v.split(",") if t}))
    return (fields[5 + bed_class_col], sec)


def combine(labels):
    """Category of a midpoint in one or more features: MULTI if their primary classes differ; union of secondaries."""
    if len(labels) == 1:
        return next(iter(labels))
    prim = {p for p, _ in labels}
    sec = tuple(sorted({t for _, s in labels for t in s}))
    return (MULTI if len(prim) > 1 else next(iter(prim)), sec)


def candidate_groups(path, bed_class_col, bed_sec_col):
    """Yield (group_key, [(score, category), ...]) in input order; group = <run>:<group>; category = (primary, secs)."""
    group, cands, last_name, last_classes = None, [], None, set()

    def close_candidate():
        if last_name is not None:
            cands.append((last_score, combine(last_classes)))

    last_score = None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name = f[3]
            run, gid, _ = name.split(":")
            g = run + ":" + gid
            cls = label_of(f, bed_class_col, bed_sec_col)
            if name == last_name:                     # same midpoint, another overlapping feature
                last_classes.add(cls)
                continue
            close_candidate()
            if g != group:
                if group is not None:
                    yield group, cands
                group, cands = g, []
            last_name, last_score, last_classes = name, int(f[4]), {cls}
        close_candidate()
        if group is not None:
            yield group, cands


def read_counts(paths):
    tot = Counter()
    for p in paths:
        with open(p) as fh:
            next(fh)
            for line in fh:
                run, mode, k, v = line.rstrip("\n").split("\t")
                tot[mode + ":" + k] += int(v)
    return tot


def pct(x, n):
    return 100.0 * x / n if n > 0 else float("nan")


def fmt(x):
    if isinstance(x, str):
        return x
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    if x != x:
        return "NA"
    return "%.6g" % x


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--candidates", required=True, help="labelled candidate midpoints (.gz)")
    ap.add_argument("--allo", required=True, help="labelled Allo midpoints (.gz)")
    ap.add_argument("--counts", nargs="+", required=True, help="step 1 count tables")
    ap.add_argument("--tolerances", required=True, help="comma-separated alignment-score tolerances, e.g. 0,6,12")
    ap.add_argument("--replicates", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--ci", type=float, required=True, help="central interval, percent (e.g. 95)")
    ap.add_argument("--max-alignments", type=int, required=True, help="Bowtie2 -k value")
    ap.add_argument("--class-col", type=int, default=7, help="1-based class column of the CenSat BED (default 7)")
    ap.add_argument("--secondary-col", type=int, default=8,
                    help="1-based secondary-class column of the CenSat BED (default 8; 0 = no secondary classes)")
    ap.add_argument("--max-gap", type=int, default=60, help="score gaps above this are pooled in the last row")
    ap.add_argument("--prefix", required=True)
    a = ap.parse_args()

    try:
        tols = sorted({int(x) for x in a.tolerances.split(",") if x.strip() != ""})
    except ValueError:
        die("--tolerances must be whole numbers, e.g. 0,6,12")
    if not tols or tols[0] < 0:
        die("--tolerances must be non-negative whole numbers")
    if 0 not in tols:
        tols = [0] + tols                         # t = 0 is the only tolerance that matches Allo's read set
    if a.replicates < 1 or not (0 < a.ci < 100):
        die("--replicates must be >= 1 and --ci between 0 and 100")

    counts = read_counts(a.counts)
    kept_expected = counts["candidates:read_pairs_kept"]
    if kept_expected == 0:
        die("step 1 kept no read pairs")

    # ---- one pass over the candidates ------------------------------------------------------------------------------
    unique = {t: Counter() for t in tols}               # class -> pairs unique at t
    patterns = {t: Counter() for t in tols}             # (k, ((class, n), ...)) -> pairs
    first = {t: Counter() for t in tols}                # class of the first listed candidate, multi-mapped pairs
    multi_cap = Counter()                               # t -> multi-mapped pairs with max_alignments candidates
    gap_hist = Counter()                                # best - score, every candidate
    second_hist = Counter()                             # best - second-best distinct score, per pair
    n_groups = n_cands = at_cap = 0
    n_in_censat = 0
    classes = set()
    for g, cands in candidate_groups(a.candidates, a.class_col, a.secondary_col):
        n_groups += 1
        n_cands += len(cands)
        if len(cands) >= a.max_alignments:
            at_cap += 1
        best = max(s for s, _ in cands)
        scores = sorted({s for s, _ in cands}, reverse=True)
        if len(cands) == 1:
            second_hist["single_candidate"] += 1
        elif len(scores) == 1:
            second_hist["all_tied"] += 1
        else:
            second_hist[min(best - scores[1], a.max_gap)] += 1
        for s, c in cands:
            gap_hist[min(best - s, a.max_gap)] += 1
            classes.add(c)
            if c[0] != NON:
                n_in_censat += 1
        for t in tols:
            sel = [c for s, c in cands if best - s <= t]
            if len(sel) == 1:
                unique[t][sel[0]] += 1
            else:
                cc = Counter(sel)
                patterns[t][(len(sel), tuple(sorted(cc.items())))] += 1
                first[t][sel[0]] += 1
                if len(cands) >= a.max_alignments:
                    multi_cap[t] += 1
    if n_groups != kept_expected:
        die("labelled candidates hold %d read pairs, step 1 kept %d (lines lost or reordered between steps)"
            % (n_groups, kept_expected))
    if n_cands != counts["candidates:candidate_pairs"]:
        die("labelled candidates hold %d candidate pairs, step 1 wrote %d" % (n_cands, counts["candidates:candidate_pairs"]))
    if n_in_censat == 0:
        die("no candidate fragment falls in any CenSat feature: check that the CenSat BED and the genome use the "
            "same chromosome names")

    # ---- Allo's placement -------------------------------------------------------------------------------------------
    allo = Counter()
    allo_by_tag = {"U": Counter(), "A": Counter(), "Z": Counter()}
    last_name, last_classes, last_tag = None, set(), None
    n_allo = 0

    def close_allo():
        if last_name is not None:
            c = combine(last_classes)
            allo[c] += 1
            allo_by_tag[last_tag][c] += 1
            classes.add(c)

    with gzip.open(a.allo, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[3] == last_name:                     # same pair, another overlapping feature (-loj)
                last_classes.add(label_of(f, a.class_col, a.secondary_col))
                continue
            close_allo()
            n_allo += 1
            last_name, last_classes, last_tag = f[3], {label_of(f, a.class_col, a.secondary_col)}, f[5]
        close_allo()

    if n_allo != counts["allo:allo_pairs"]:
        die("labelled Allo pairs %d != step 1 count %d (lines lost between steps)" % (n_allo, counts["allo:allo_pairs"]))

    # categories = (primary, secondary classes); report rows = sets of categories
    classes.add(NON_CAT)
    cat_list = sorted(classes)
    idx = {c: i for i, c in enumerate(cat_list)}
    C = len(cat_list)
    prims = {p for p, _ in cat_list}
    prim_list = sorted(p for p in prims if p not in (NON, MULTI)) + [p for p in (MULTI, NON) if p in prims]
    sec_list = sorted({t for _, s in cat_list for t in s})
    row_defs = [("primary", p, [i for i, c in enumerate(cat_list) if c[0] == p]) for p in prim_list]
    row_defs.append(("primary", ANY, [i for i, c in enumerate(cat_list) if c[0] != NON]))
    if a.secondary_col:
        row_defs += [("secondary", s, [i for i, c in enumerate(cat_list) if s in c[1]]) for s in sec_list]
        row_defs.append(("secondary", NO_SEC, [i for i, c in enumerate(cat_list) if c[0] != NON and not c[1]]))

    # ---- random allocation ------------------------------------------------------------------------------------------
    rs = np.random.RandomState(a.seed)                 # legacy generator: same stream for a given seed on any NumPy
    lo_q, hi_q = (100 - a.ci) / 2, 100 - (100 - a.ci) / 2
    rows = []
    summary = [("sample", a.sample), ("seed", a.seed), ("replicates", a.replicates), ("ci_percent", a.ci),
               ("tolerances", ",".join(map(str, tols))), ("bowtie2_max_alignments", a.max_alignments),
               ("numpy_version", np.__version__)]
    for k in ("read_pairs", "excluded_with_N", "excluded_no_pair_alignment", "read_pairs_kept", "candidate_pairs",
              "r1_without_AS_YS"):
        summary.append((k, counts["candidates:" + k]))
    summary.append(("read_pairs_with_max_alignments", at_cap))
    for k in ("allo_pairs", "allo_pairs_U", "allo_pairs_A", "allo_pairs_Z", "r1_not_concordant",
              "secondary_without_allo_tag"):
        summary.append(("allo_" + k if not k.startswith("allo") else k, counts["allo:" + k]))
    summary.append(("allo_pairs_minus_kept_pairs", counts["allo:allo_pairs"] - n_groups))
    summary += [("censat_primary_classes", len([p for p in prim_list if p != NON])),
                ("censat_secondary_classes", len(sec_list)), ("censat_categories", C)]

    N = n_groups
    allo_multi_total = sum(allo_by_tag["A"].values()) + sum(allo_by_tag["Z"].values())
    mqc = {}
    for t in tols:
        U = np.zeros(C)
        for c, v in unique[t].items():
            U[idx[c]] = v
        M = sum(patterns[t].values())
        E = U.copy()
        R = np.tile(U, (a.replicates, 1))
        pat_cols = []                                  # (n_pairs, set of category columns) for the upper bound
        for key in sorted(patterns[t]):                # fixed order -> reproducible draws
            k, cc = key
            n_pairs = patterns[t][key]
            cols = [idx[c] for c, _ in cc]
            p = np.array([v for _, v in cc], dtype=float) / k
            for j, col in enumerate(cols):
                E[col] += n_pairs * p[j]
            pat_cols.append((n_pairs, frozenset(cols)))
            R[:, cols] += rs.multinomial(n_pairs, p, size=a.replicates)
        F = np.zeros(C)
        for c, v in first[t].items():
            F[idx[c]] += v
        F += U
        assert abs(R.sum(axis=1) - N).max() < 1e-6, "random replicates do not add up"
        summary += [("unique_pairs_tol%d" % t, int(U.sum())), ("multi_pairs_tol%d" % t, M),
                    ("multi_pairs_at_max_alignments_tol%d" % t, multi_cap[t]),
                    ("class_patterns_tol%d" % t, len(patterns[t]))]

        def emit(level, name, col_sel):
            sel = frozenset(col_sel)
            u = U[col_sel].sum()
            pick = lambda X: X[..., col_sel].sum(axis=-1)
            # upper bound: each multi-mapped pair counted once if any of its candidates is in the row's categories
            up = u + sum(n for n, cols in pat_cols if cols & sel)
            r = pick(R) * 100.0 / N
            rm = (pick(R) - u) * 100.0 / M if M > 0 else np.full(a.replicates, np.nan)
            cl = [cat_list[i] for i in col_sel]
            al = sum(allo[c] for c in cl)
            al_m = sum(allo_by_tag["A"][c] + allo_by_tag["Z"][c] for c in cl)
            al_z = sum(allo_by_tag["Z"][c] for c in cl)
            row = [t, name, int(u), pct(u, N), pct(up, N), pct(pick(E), N), float(r.mean()),
                   float(np.percentile(r, lo_q)), float(np.percentile(r, hi_q)), pct(pick(F), N), int(al),
                   pct(al, counts["allo:allo_pairs"]),
                   pct(pick(E) - u, M), float(np.nanmean(rm)) if M else float("nan"),
                   float(np.percentile(rm, lo_q)) if M else float("nan"),
                   float(np.percentile(rm, hi_q)) if M else float("nan"),
                   pct(pick(F) - u, M), pct(al_m, allo_multi_total), int(al_z), level]
            rows.append(row)
            return row

        for level, name, cols in row_defs:
            row = emit(level, name, cols)
            if level == "primary" and name == ANY:
                anyrow = row
        if t == 0:
            mqc = {"pct_unique_only": anyrow[3], "pct_upper": anyrow[4], "pct_random_mean": anyrow[6],
                   "pct_random_lo": anyrow[7], "pct_random_hi": anyrow[8], "pct_first_listed": anyrow[9],
                   "pct_allo": anyrow[11], "multi_pct": pct(M, N)}

    header = ["tolerance", "censat_class", "unique_pairs", "pct_lower_unique_only", "pct_upper", "pct_expected_random",
              "pct_random_mean", "pct_random_lo", "pct_random_hi", "pct_first_listed", "allo_pairs", "pct_allo",
              "multi_pct_expected_random", "multi_pct_random_mean", "multi_pct_random_lo", "multi_pct_random_hi",
              "multi_pct_first_listed", "multi_pct_allo", "allo_pairs_ZZ", "level"]
    outs = {}

    def write(path, lines):
        tmp = path + ".tmp"
        with open(tmp, "w") as fh:
            fh.writelines(lines)
        outs[tmp] = path

    write(a.prefix + ".allo_qc.censat.tsv",
          ["\t".join(header) + "\n"] + ["\t".join(fmt(x) for x in r) + "\n" for r in rows])
    gap_keys = sorted(k for k in set(gap_hist) | set(second_hist) if isinstance(k, int))
    cum = 0
    glines = ["score_gap\tcandidate_alignments\tcandidates_within_gap_cumulative\tpairs_second_best_gap\n"]
    for k in gap_keys:
        cum += gap_hist[k]
        lab = ("%d+" % k) if k == a.max_gap else str(k)
        glines.append("%s\t%d\t%d\t%d\n" % (lab, gap_hist[k], cum, second_hist[k]))
    for k in ("all_tied", "single_candidate"):
        glines.append("%s\t\t\t%d\n" % (k, second_hist[k]))
    write(a.prefix + ".allo_qc.score_gaps.tsv", glines)
    write(a.prefix + ".allo_qc.summary.tsv", ["metric\tvalue\n"] + ["%s\t%s\n" % (k, fmt(v)) for k, v in summary])
    write(a.prefix + ".allo_qc_mqc.tsv", ["%s\t%s\n" % (a.sample, "\t".join(fmt(mqc[k]) for k in
          ("multi_pct", "pct_unique_only", "pct_random_lo", "pct_random_mean", "pct_random_hi", "pct_first_listed",
           "pct_allo", "pct_upper")))])
    for tmp, path in outs.items():
        os.replace(tmp, path)
    sys.stderr.write("%s: %d read pairs, %d candidate pairs, %d CenSat primary classes, %d secondary classes, "
                     "%d categories, tolerances %s\n"
                     % (a.sample, N, n_cands, len([p for p in prim_list if p != NON]), len(sec_list), C, tols))



if __name__ == "__main__":
    main()
