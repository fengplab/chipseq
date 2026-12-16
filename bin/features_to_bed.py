#!/usr/bin/env python3

"""
Convert RepeatMasker / CenSat annotations to a sorted, chromosome-size-aware BED6+2 file
(chrom, start, end, name, score, strand, class, family) ready for bedToBigBed with
assets/feature_bed6plus2.as.

Supported inputs (optionally gzipped, auto-detected with --format auto):
  rmsk_out   RepeatMasker *.out file (3 header lines, whitespace separated)
  ucsc_rmsk  UCSC rmsk table dump (rmsk.txt[.gz]; 17 columns starting with 'bin')
  bed        Any BED3+ file (e.g. the T2T CenSat BED). Class/family are taken from columns 7/8 when
             they look like text (BED6+2 produced by this script), otherwise derived from the name.

CenSat (--type censat):
  primary class    the name without its parenthetical description and trailing '_<number>' parts
                   ('gsat_1_1(GSATII)' -> 'gsat'), then mapped with --class-map (raw_class -> primary_class;
                   e.g. merging X/Y twins). Unlisted raw classes keep their own name.
  secondary classes the comma-separated entries inside the parentheses ('gsat_1_1(GSATII)' -> 'GSATII';
                   'censat_Y_13(A,B,C)' -> A, B, C), written to the family column (comma-separated, 'NA' if none).
  --class-report PREFIX writes PREFIX.censat_classification.txt (a readable summary: reclassification, secondary
                   classes per primary class and across primary classes, parsing artifacts) and
                   PREFIX.censat_secondary.tsv (one row per feature and secondary class).
"""

import argparse
import gzip
import re
import sys


def open_any(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path, "r")


def read_chrom_sizes(path):
    sizes = {}
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[1].isdigit():
                sizes[fields[0]] = int(fields[1])
    return sizes


def build_chrom_matcher(sizes, alias_path=None):
    """Map feature chromosome names onto genome names: exact, alias table, +/- 'chr' prefix, chrM <-> MT."""
    alias = {}
    if alias_path:
        with open_any(alias_path) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                names = line.split()
                target = next((n for n in names if n in sizes), None)
                if target:
                    for n in names:
                        alias[n] = target

    cache = {}

    def match(chrom):
        if chrom in cache:
            return cache[chrom]
        if chrom in sizes:
            res = (chrom, "exact")
        elif chrom in alias:
            res = (alias[chrom], "alias")
        elif "chr" + chrom in sizes:
            res = ("chr" + chrom, "add_chr")
        elif chrom.startswith("chr") and chrom[3:] in sizes:
            res = (chrom[3:], "remove_chr")
        elif chrom in ("chrM", "M") and "MT" in sizes:
            res = ("MT", "mito")
        elif chrom == "MT" and "chrM" in sizes:
            res = ("chrM", "mito")
        else:
            res = (None, "not_in_genome")
        cache[chrom] = res
        return res

    return match, cache


def censat_class(name):
    """'hor_1(S1C1/5/19H1L)' -> 'hor'; 'active_hor(S3C1H1L)' -> 'active_hor'; 'hsat2_2' -> 'hsat2'; 'ct_1_1(p_arm)' -> 'ct'."""
    base = re.sub(r"\(.*$", "", name)
    base = re.sub(r"(_\d+)+$", "", base)
    return base if base else name


SECONDARY_OK = re.compile(r"^[A-Za-z0-9_./+\-]+$")


def censat_secondary(name):
    """Secondary classes from the parenthetical description, and any parsing artifacts found."""
    i = name.find("(")
    if i < 0:
        return [], (["unbalanced_parentheses"] if ")" in name else [])
    artifacts = []
    j = name.rfind(")")
    if j < i:
        inner = name[i + 1:]
        artifacts.append("unclosed_parenthesis")
    else:
        inner = name[i + 1:j]
        if name[j + 1:].strip():
            artifacts.append("text_after_parenthesis")
    if "(" in inner or ")" in inner:
        artifacts.append("nested_parentheses")
    raw = [t.strip() for t in inner.split(",")]
    if any(t == "" for t in raw):
        artifacts.append("empty_entry")
    tokens = []
    for t in raw:
        if t and t not in tokens:
            tokens.append(t)
        elif t:
            artifacts.append("repeated_entry")
    for t in tokens:
        if not SECONDARY_OK.match(t):
            artifacts.append("unusual_characters")
            break
    return tokens, artifacts


def read_class_map(path):
    """raw_class -> primary_class (TSV; '#' comments)."""
    m = {}
    if not path:
        return m
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or not f[0].strip() or not f[1].strip():
                sys.exit("ERROR: {} line {}: expected raw_class<TAB>primary_class".format(path, n))
            if f[0] in m and m[f[0]] != f[1]:
                sys.exit("ERROR: {} maps '{}' twice ({} and {})".format(path, f[0], m[f[0]], f[1]))
            m[f[0].strip()] = f[1].strip()
    return m


def split_repeat_name(name):
    """RepeatMasker style 'AluY#SINE/Alu' -> ('AluY', 'SINE', 'Alu')."""
    if "#" in name:
        rep, cls = name.split("#", 1)
        fam = cls.split("/", 1)[1] if "/" in cls else cls
        return rep, cls.split("/", 1)[0], fam
    return name, None, None


def split_class_family(class_family):
    """'SINE/Alu' -> ('SINE', 'Alu'); 'Simple_repeat' -> ('Simple_repeat', 'Simple_repeat')."""
    if "/" in class_family:
        cls, fam = class_family.split("/", 1)
        return cls, fam
    return class_family, class_family


def detect_format(path):
    with open_any(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            s = line.strip()
            if s.startswith("SW") or s.startswith("score") or s.startswith("There were no repetitive"):
                return "rmsk_out"
            if s.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 17 and fields[0].isdigit() and fields[6].isdigit() and fields[7].isdigit():
                return "ucsc_rmsk"
            ws = s.split()
            if len(ws) >= 15 and ws[5].isdigit() and ws[6].isdigit() and ws[8] in ("+", "C"):
                return "rmsk_out"
            return "bed"
    return "bed"


def parse_rmsk_out(fh):
    for line in fh:
        ws = line.split()
        if len(ws) < 15 or not ws[0].isdigit():
            continue
        chrom, start, end = ws[4], int(ws[5]) - 1, int(ws[6])
        strand = "-" if ws[8] == "C" else "+"
        rep_name = ws[9]
        cls, fam = split_class_family(ws[10])
        score = int(ws[0])
        yield chrom, start, end, rep_name, score, strand, cls, fam


def parse_ucsc_rmsk(fh):
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 13 or not f[6].isdigit():
            continue
        yield f[5], int(f[6]), int(f[7]), f[10], int(f[1]), f[9], f[11], f[12]


def parse_bed(fh, feature_type):
    for line in fh:
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 3 or not (f[1].isdigit() and f[2].isdigit()):
            continue
        chrom, start, end = f[0], int(f[1]), int(f[2])
        name = f[3] if len(f) > 3 and f[3] else "{}:{}-{}".format(chrom, start, end)
        score = f[4] if len(f) > 4 else "0"
        strand = f[5] if len(f) > 5 and f[5] in ("+", "-", ".") else "."
        cls = fam = None
        # BED6+2 written by this script (or compatible): text columns 7 and 8
        if len(f) >= 8 and not re.match(r"^-?\d+$", f[6]) and not re.match(r"^-?\d+$", f[7]):
            cls, fam = f[6], f[7]
        if cls is None:
            rep, c, fm = split_repeat_name(name)
            if c is not None:
                name, cls, fam = rep, c, fm
        if cls is None:
            if feature_type == "censat":
                cls = censat_class(name)
                fam = None          # secondary classes, parsed from the full name in main()
            else:
                cls = name
                fam = name
        yield chrom, start, end, name, score, strand, cls, fam


def clean_score(score):
    try:
        return max(0, min(1000, int(float(score))))
    except (TypeError, ValueError):
        return 0


def clean_text(text):
    text = str(text).strip().replace("\t", "_").replace(" ", "_")
    return text if text else "NA"


# bedToBigBed rejects text fields longer than 255 characters ("name ... is too long"). CenSat v2.1 has names
# that list many subunit families, e.g. 'censat_Y_13(COMP-subunit_RBMY_..., ..., SAT_rnd-1_family-10)'.
MAX_FIELD = 255
TRUNC_MARK = "..."


def fit_field(text, counter, what):
    """Shorten a name/family label to MAX_FIELD bytes (ending in '...'); count each shortened field."""
    raw = text.encode()
    if len(raw) <= MAX_FIELD:
        return text
    counter[what] = counter.get(what, 0) + 1
    return raw[: MAX_FIELD - len(TRUNC_MARK)].decode(errors="ignore") + TRUNC_MARK


def main(args=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", help="RepeatMasker .out, UCSC rmsk.txt or BED file (optionally gzipped)")
    parser.add_argument("chrom_sizes", help="Chromosome sizes file (chrom<TAB>size)")
    parser.add_argument("output", help="Output BED6+2 file")
    parser.add_argument("--format", choices=["auto", "rmsk_out", "ucsc_rmsk", "bed"], default="auto")
    parser.add_argument("--type", choices=["repeatmasker", "censat", "generic"], default="generic")
    parser.add_argument("--alias", default=None, help="Chromosome alias table (e.g. UCSC chromAlias.txt)")
    parser.add_argument("--report", default=None, help="Write a chromosome matching report here")
    parser.add_argument("--allow_none", action="store_true", help="Write an empty file instead of failing when no feature matches the genome")
    parser.add_argument("--class-map", default=None, help="CenSat raw_class -> primary_class TSV (--type censat)")
    parser.add_argument("--class-report", default=None, help="CenSat: write PREFIX.censat_classification.txt and PREFIX.censat_secondary.tsv")
    a = parser.parse_args(args)

    sizes = read_chrom_sizes(a.chrom_sizes)
    match, matched = build_chrom_matcher(sizes, a.alias)
    per_chrom = {}
    fmt = detect_format(a.input) if a.format == "auto" else a.format
    sys.stderr.write("Input format: {}\n".format(fmt))

    records, skipped_chrom, skipped_len = [], 0, 0
    shortened = {}
    class_map = read_class_map(a.class_map) if a.type == "censat" else {}
    censat_rows = []        # (chrom, start, end, full name, raw class, primary class, [secondary], [artifacts])
    with open_any(a.input) as fh:
        if fmt == "rmsk_out":
            it = parse_rmsk_out(fh)
        elif fmt == "ucsc_rmsk":
            it = parse_ucsc_rmsk(fh)
        else:
            it = parse_bed(fh, a.type)
        for chrom, start, end, name, score, strand, cls, fam in it:
            src = chrom
            chrom, how = match(chrom)
            per_chrom[src] = per_chrom.get(src, 0) + 1
            if chrom is None:
                skipped_chrom += 1
                continue
            start, end = max(0, start), min(end, sizes[chrom])
            if end <= start:
                skipped_len += 1
                continue
            if a.type == "censat":
                raw_cls = cls
                if fam is None:     # derived from the name: map the raw class, parse the secondary classes
                    secondary, artifacts = censat_secondary(name)
                else:               # already classified (BED6+2 from this script): keep its secondary classes
                    secondary = [] if fam in ("NA", "") else fam.split(",")
                    artifacts = []
                cls = class_map.get(raw_cls, raw_cls)
                secondary = [clean_text(s) for s in secondary]
                fam = ",".join(secondary) if secondary else "NA"
                censat_rows.append((chrom, start, end, name, raw_cls, cls, secondary, artifacts))
            # The class is derived above from the full name; only the display labels are shortened
            cls = clean_text(cls)
            if len(cls.encode()) > MAX_FIELD:
                sys.exit("ERROR: class '{}...' is longer than {} characters; bedToBigBed cannot store it".format(cls[:40], MAX_FIELD))
            # family is an lstring in feature_bed6plus2.as (no length limit), so CenSat secondary-class lists are
            # kept whole; other feature types keep the 255-character cut for older .as files
            fam_out = clean_text(fam) if a.type == "censat" else fit_field(clean_text(fam), shortened, "family")
            records.append((chrom, start, end, fit_field(clean_text(name), shortened, "name"), clean_score(score), strand,
                            cls, fam_out))

    # bedToBigBed requires 'sort -k1,1 -k2,2n' ordering (byte-wise chromosome names)
    records.sort(key=lambda r: (r[0].encode(), r[1], r[2]))
    with open(a.output, "w") as out:
        for r in records:
            out.write("\t".join(map(str, r)) + "\n")

    if a.type == "censat" and a.class_report:
        write_censat_report(a.class_report, censat_rows, class_map)

    if a.report:
        with open(a.report, "w") as rep:
            rep.write("feature_chrom\tgenome_chrom\tmatch\tn_features\n")
            for src, n in sorted(per_chrom.items()):
                tgt, how = matched[src]
                rep.write("{}\t{}\t{}\t{}\n".format(src, tgt or "NA", how, n))

    sys.stderr.write(
        "Wrote {} features; skipped {} on chromosomes absent from the genome and {} empty after clipping\n".format(
            len(records), skipped_chrom, skipped_len
        )
    )
    if shortened:
        sys.stderr.write(
            "Shortened to {} characters (ending in '{}') for bedToBigBed: {}; classes were taken from the full names\n".format(
                MAX_FIELD, TRUNC_MARK, ", ".join("{} {} fields".format(n, k) for k, n in sorted(shortened.items()))))
    if not records and a.allow_none:
        sys.stderr.write(
            "WARNING: no features matched the genome chromosome names (feature chromosomes, e.g.: {}; genome: {}). "
            "This feature set will be skipped.\n".format(" ".join(sorted(per_chrom)[:5]), " ".join(sorted(sizes)[:5])))
        return 0
    if not records:
        sys.exit(
            "ERROR: no features left after matching to the genome chromosome names.\n"
            "  feature chromosomes, e.g.: {}\n  genome chromosomes,  e.g.: {}\n"
            "  Provide a chromosome alias table with --feature_chrom_alias (e.g. UCSC <assembly>.chromAlias.txt).".format(
                " ".join(sorted(per_chrom)[:5]), " ".join(sorted(sizes)[:5])
            )
        )


def write_censat_report(prefix, rows, class_map):
    """Readable summary of the CenSat reclassification and secondary-class parsing, plus a long table."""
    from collections import Counter, defaultdict

    n = len(rows)
    with_sec = sum(1 for r in rows if r[6])
    raw_n, raw_bp, raw_to = Counter(), Counter(), {}
    pri_n, pri_bp, pri_with = Counter(), Counter(), Counter()
    sec_n, sec_bp = Counter(), Counter()
    sec_by_pri = defaultdict(Counter)
    pri_by_sec = defaultdict(Counter)
    n_sec_per_feature = Counter()
    artifacts = defaultdict(list)
    for chrom, s, e, name, raw, pri, sec, art in rows:
        bp = e - s
        raw_n[raw] += 1
        raw_bp[raw] += bp
        raw_to[raw] = pri
        pri_n[pri] += 1
        pri_bp[pri] += bp
        n_sec_per_feature[len(sec)] += 1
        if sec:
            pri_with[pri] += 1
        for t in sec:
            sec_n[t] += 1
            sec_bp[t] += bp
            sec_by_pri[pri][t] += 1
            pri_by_sec[t][pri] += 1
        for x in art:
            artifacts[x].append(name)

    def table(header, lines):
        w = [max(len(str(c)) for c in col) for col in zip(header, *lines)] if lines else [len(h) for h in header]
        out = ["  " + "  ".join(str(c).ljust(w[i]) for i, c in enumerate(header))]
        out += ["  " + "  ".join(str(c).ljust(w[i]) for i, c in enumerate(l)) for l in lines]
        return out

    L = []
    L.append("CenSat classification summary")
    L.append("=" * 30)
    L.append("Features on this genome's chromosomes: {}".format(n))
    L.append("With at least one secondary class:    {} ({:.1f}%)".format(with_sec, 100.0 * with_sec / n if n else 0))
    L.append("Without a secondary class:            {}".format(n - with_sec))
    L.append("Distinct primary classes: {}; distinct secondary classes: {}".format(len(pri_n), len(sec_n)))
    L.append("Secondary classes per feature: " + ", ".join("{} -> {} features".format(k, v) for k, v in sorted(n_sec_per_feature.items())))
    L.append("")
    L.append("1. Reclassification (raw class from the name -> primary class)")
    lines = []
    for raw in sorted(raw_n, key=lambda r: (raw_to[r], r)):
        how = "merged" if raw_to[raw] != raw else ("kept separate (map)" if raw in class_map else "unchanged")
        lines.append((raw, raw_to[raw], how, raw_n[raw], raw_bp[raw]))
    L += table(("raw_class", "primary_class", "action", "features", "bp"), lines)
    unused = sorted(k for k in class_map if k not in raw_n)
    if unused:
        L.append("  Class-map entries not found in this file: " + ", ".join(unused))
    L.append("")
    L.append("2. Primary classes")
    L += table(("primary_class", "features", "bp", "with_secondary", "distinct_secondary"),
               [(p, pri_n[p], pri_bp[p], pri_with[p], len(sec_by_pri[p])) for p in sorted(pri_n)])
    L.append("")
    L.append("3. Secondary classes within each primary class (features)")
    for p in sorted(pri_n):
        if not sec_by_pri[p]:
            L.append("  {}: none".format(p))
            continue
        items = sorted(sec_by_pri[p].items(), key=lambda kv: (-kv[1], kv[0]))
        L.append("  {} ({} distinct): ".format(p, len(items)) + ", ".join("{} ({})".format(t, c) for t, c in items))
    L.append("")
    L.append("4. Secondary classes across primary classes")
    lines = []
    for t in sorted(sec_n, key=lambda t: (-len(pri_by_sec[t]), -sec_n[t], t)):
        lines.append((t, sec_n[t], sec_bp[t], len(pri_by_sec[t]), ",".join(sorted(pri_by_sec[t])), "yes" if t.endswith("L") else ""))
    L += table(("secondary_class", "features", "bp", "n_primary", "primary_classes", "ends_in_L"), lines)
    L.append("  Ending in 'L': {} secondary classes, {} features".format(
        sum(1 for t in sec_n if t.endswith("L")), sum(c for t, c in sec_n.items() if t.endswith("L"))))
    L.append("")
    L.append("5. Possible parsing artifacts")
    checks = [("unclosed_parenthesis", "'(' without a closing ')'"),
              ("unbalanced_parentheses", "')' without an opening '('"),
              ("text_after_parenthesis", "text after the closing ')'"),
              ("nested_parentheses", "parentheses inside the description"),
              ("empty_entry", "empty entry between commas"),
              ("repeated_entry", "the same secondary class twice in one name"),
              ("unusual_characters", "characters other than letters, digits and _ . / + -")]
    for key, desc in checks:
        names = artifacts.get(key, [])
        L.append("  {} ({}): {} features".format(key, desc, len(names)))
        for nm in names[:10]:
            L.append("      " + nm)
        if len(names) > 10:
            L.append("      ... {} more (all in the .censat_secondary.tsv table)".format(len(names) - 10))
    long_tokens = sorted({t for t in sec_n if len(t) > 40}, key=len, reverse=True)
    L.append("  secondary classes longer than 40 characters: {}".format(len(long_tokens)))
    for t in long_tokens[:10]:
        L.append("      " + t)
    singletons = sorted(t for t in sec_n if sec_n[t] == 1)
    L.append("  secondary classes seen on only one feature: {}".format(len(singletons)))
    for t in singletons[:20]:
        L.append("      " + t)
    if len(singletons) > 20:
        L.append("      ... {} more".format(len(singletons) - 20))
    with open(prefix + ".censat_classification.txt", "w") as fh:
        fh.write("\n".join(L) + "\n")
    with open(prefix + ".censat_secondary.tsv", "w") as fh:
        fh.write("chrom\tstart\tend\tname\traw_class\tprimary_class\tsecondary_class\tn_secondary\tartifacts\n")
        for chrom, s, e, name, raw, pri, sec, art in rows:
            for t in (sec or ["NA"]):
                fh.write("\t".join(map(str, (chrom, s, e, name, raw, pri, t, len(sec), ",".join(art) or "NA"))) + "\n")


if __name__ == "__main__":
    sys.exit(main())
