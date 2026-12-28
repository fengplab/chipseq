#!/usr/bin/env python3
"""Alignment-rate screen: combine per-subsample statistics into a run table and a library table.

Runs (samplesheet rows):
  status  PASS               first subsample passed
          PASS_ON_RESAMPLE   first subsample failed within z * SE of the threshold; the second passed
          FAIL               failed (directly, or on both subsamples)
  flags   RESAMPLED, LOW_READS (fewer fragments in the run than requested), INPUT_FAILED / INPUT_MISSING (IP runs,
          from their library's input)
  The final rate is the second subsample's for re-sampled runs.

Libraries (runs with the same sample and replicate, merged by the main workflow):
  pooled rate = sum(w_i * p_i), w_i = run fragments / library fragments;  SE = sqrt(sum(w_i^2 * SE_i^2))
  status  PASS if pooled rate >= threshold, else FAIL
  flags   RUN_FAILED (a run failed), RUN_PASSED_ON_RESAMPLE, LOW_READS, and for IP libraries INPUT_FAILED (their
          input library failed) or INPUT_MISSING (their input is not in the samplesheet)
"""
import argparse
import math
import sys
from collections import OrderedDict

RUN_COLS = ["library", "run_id", "type", "antibody", "control", "layout", "total_fragments"]
ATTEMPT_COLS = ["seed", "sampled_fragments", "fragments_after_trim", "aligned_fragments", "pct_aligned", "se_pct"]
SPLIT_COLS = ["pct_host", "pct_viral", "pct_excluded_contigs"]


def die(msg):
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(1)


def read_rows(paths):
    rows = []
    for p in paths:
        with open(p) as fh:
            lines = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
        if len(lines) != 2:
            die("%s: expected a header and one row" % p)
        rows.append(dict(zip(lines[0], lines[1])))
    return rows


def fnum(x):
    return float("nan") if x in ("NA", "") else float(x)


def fmt(x, nd=4):
    return "NA" if x is None or (isinstance(x, float) and math.isnan(x)) else ("%.*f" % (nd, x))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stats", nargs="+", help="per-subsample TSVs from screen_run_stats.py")
    ap.add_argument("--threshold", type=float, required=True)
    ap.add_argument("--out-runs", required=True)
    ap.add_argument("--out-libraries", required=True)
    a = ap.parse_args()

    rows = read_rows(a.stats)
    runs = OrderedDict()
    for r in sorted(rows, key=lambda r: (r["library"], r["run_id"], int(r["attempt"]))):
        key = r["run_id"]
        runs.setdefault(key, {})
        if r["attempt"] in runs[key]:
            die("run %s has two attempt-%s rows" % (key, r["attempt"]))
        runs[key][r["attempt"]] = r

    t = a.threshold
    out_runs = []
    for rid, att in runs.items():
        if "1" not in att:
            die("run %s has no first subsample" % rid)
        a1, a2 = att["1"], att.get("2")
        flags = []
        if a1["decision"] == "RESAMPLE":
            if a2 is None:
                die("run %s was marked for re-sampling but has no second subsample" % rid)
            status = "PASS_ON_RESAMPLE" if a2["decision"] == "PASS" else "FAIL"
            flags.append("RESAMPLED")
            final = a2
        else:
            if a2 is not None:
                die("run %s has a second subsample but its first was %s" % (rid, a1["decision"]))
            status = a1["decision"]
            final = a1
        if int(final["sampled_fragments"]) < int(final["requested_fragments"]):
            flags.append("LOW_READS")
        out_runs.append({"a1": a1, "a2": a2, "final": final, "status": status, "flags": flags})

    # libraries
    libs = OrderedDict()
    for r in out_runs:
        libs.setdefault(r["final"]["library"], []).append(r)
    out_libs = OrderedDict()
    for lib, rs in libs.items():
        first = rs[0]["final"]
        tot = sum(int(r["final"]["total_fragments"]) for r in rs)
        if tot == 0:
            die("library %s has no reads" % lib)
        pooled = se2 = 0.0
        for r in rs:
            w = int(r["final"]["total_fragments"]) / tot
            pooled += w * fnum(r["final"]["pct_aligned"])
            se = fnum(r["final"]["se_pct"])
            se2 += (w * w * se * se) if not math.isnan(se) else float("nan")
        flags = []
        if any(r["status"] == "FAIL" for r in rs):
            flags.append("RUN_FAILED")
        if any(r["status"] == "PASS_ON_RESAMPLE" for r in rs):
            flags.append("RUN_PASSED_ON_RESAMPLE")
        if any("LOW_READS" in r["flags"] for r in rs):
            flags.append("LOW_READS")
        out_libs[lib] = {"type": first["type"], "antibody": first["antibody"], "control": first["control"],
                         "layout": first["layout"], "n_runs": len(rs), "total_fragments": tot,
                         "pooled_pct": pooled, "pooled_se": math.sqrt(se2) if not math.isnan(se2) else float("nan"),
                         "status": "PASS" if pooled >= t else "FAIL", "flags": flags}
    # IP -> input
    input_flag = {}
    for lib, L in out_libs.items():
        if L["type"] != "IP":
            continue
        ctrl = L["control"]
        if ctrl not in out_libs:
            input_flag[lib] = "INPUT_MISSING"
        elif out_libs[ctrl]["status"] == "FAIL":
            input_flag[lib] = "INPUT_FAILED"
        if lib in input_flag:
            L["flags"].append(input_flag[lib])
    for r in out_runs:
        f = input_flag.get(r["final"]["library"])
        if f:
            r["flags"].append(f)

    hdr = (RUN_COLS + ["first_" + c for c in ATTEMPT_COLS] + ["second_" + c for c in ATTEMPT_COLS]
           + ["final_pct_aligned", "final_se_pct"] + SPLIT_COLS + ["threshold_pct", "status", "flags"])
    with open(a.out_runs, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in out_runs:
            f, a1, a2 = r["final"], r["a1"], r["a2"]
            vals = [f[c] for c in RUN_COLS] + [a1[c] for c in ATTEMPT_COLS]
            vals += [a2[c] for c in ATTEMPT_COLS] if a2 else ["NA"] * len(ATTEMPT_COLS)
            vals += [f["pct_aligned"], f["se_pct"]] + [f[c] for c in SPLIT_COLS]
            vals += ["%g" % t, r["status"], ",".join(r["flags"]) or "NA"]
            fh.write("\t".join(vals) + "\n")
    with open(a.out_libraries, "w") as fh:
        fh.write("\t".join(["library", "type", "antibody", "control", "layout", "n_runs", "total_fragments",
                            "pooled_pct_aligned", "pooled_se_pct", "threshold_pct", "status", "flags"]) + "\n")
        for lib, L in out_libs.items():
            fh.write("\t".join([lib, L["type"], L["antibody"], L["control"], L["layout"], str(L["n_runs"]),
                                str(L["total_fragments"]), fmt(L["pooled_pct"]), fmt(L["pooled_se"]), "%g" % t,
                                L["status"], ",".join(L["flags"]) or "NA"]) + "\n")
    n_fail = sum(1 for L in out_libs.values() if L["status"] == "FAIL")
    sys.stderr.write("%d runs (%d PASS, %d PASS_ON_RESAMPLE, %d FAIL); %d libraries, %d FAIL, %d IPs with input flags\n"
                     % (len(out_runs), sum(r["status"] == "PASS" for r in out_runs),
                        sum(r["status"] == "PASS_ON_RESAMPLE" for r in out_runs),
                        sum(r["status"] == "FAIL" for r in out_runs), len(out_libs), n_fail, len(input_flag)))


if __name__ == "__main__":
    main()
