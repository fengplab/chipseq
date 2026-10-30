#!/usr/bin/env python3
#SBATCH --job-name=chipseq_preflight
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=logs/preflight_%j.out
#SBATCH --error=logs/preflight_%j.out
"""
Pre-flight check of a nf-core/chipseq (modified) run on the Slurm cluster: reference files, params file, Nextflow
config and the Slurm/cluster environment, without running the pipeline. Replaces preflight_reference.py and
slurm_preflight.sh.

   1. pipeline + params   the chipseq/ checkout is the current version; params keys are known; files they name exist;
                          --aligner is bowtie2 when --viral_fasta / --exclude_contigs are used
   2. host FASTA          readable, unique names, mitochondrion present
   3. --chrom_alias       every host sequence gets a name; no collisions; mitochondrion -> chrM
   4. same assembly       (optional) chromosome lengths identical to the RefSeq FASTA the GTF was made for
   5. GTF                 chromosome names match the renamed genome; genes inside the chromosomes
   6. --viral_fasta       readable, unique names, no clash with host names
   7. --exclude_contigs   every name exists in the final genome
   8. blacklist           names match; intervals inside the chromosomes
   9. --bowtie2_index     compatible with --chrom_alias / --viral_fasta; no sequence missing, none extra
  10. Nextflow config     as written (every -c file) and as resolved by 'nextflow config' (when Nextflow loads):
                          Slurm executor and partition, --ntasks and --cpus-per-task on every job, no time limits,
                          resourceLimits, Singularity loaded in every task, no 'apptainer', image cache not on NFS
  11. Slurm and cluster   a job can submit, query and cancel jobs; 'module load singularity' works in a job and in a
                          job submitted by a job; launch directory on a file system with locking (not NFS);
                          resourceLimits fit the partition's nodes; your job limits
  12. environment         Singularity images cached (prefetch_singularity_images.sh --check), free disk space

Inputs: --params and --config (repeatable, in the order the run uses them). Without them, PARAMS_FILE, NF_CONFIGS and
NF_PROFILE are read from the run script, and GENOME/GTF from its --species block (default Human).

Submit from the launch directory (section 11 submits two tiny test jobs; it takes a few minutes):
    mkdir -p logs && module load singularity && sbatch preflight.py --params nextflow-params.yml \\
        --config nextflow-slurm.config --config slurm_resources.config
    sbatch preflight.py --run-script run_chipseq_slurm_mouse.sh --species Mouse          # mouse set-up
    python3 preflight.py --skip-slurm-jobs ...          # on a login node: no test jobs
Exit status 0 = no FAIL lines.
"""

import argparse
import fcntl
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import OrderedDict

MODULE_INIT = ('if ! type module >/dev/null 2>&1; then for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh '
               '/usr/share/lmod/lmod/init/bash; do [ -f "$f" ] && source "$f" && break; done; fi')

RESULTS = {"PASS": 0, "WARN": 0, "FAIL": 0}
MITO_LEN = 16569


def say(level, msg):
    if level in RESULTS:
        RESULTS[level] += 1
    print(f"{level:5} {msg}", flush=True)


def section(title):
    print(f"\n== {title} ==", flush=True)


def open_any(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path, "r")


def short(names, n=8):
    names = list(names)
    return ", ".join(names[:n]) + (f" ... (+{len(names) - n} more)" if len(names) > n else "")


# ---------------------------------------------------------------------------------------------------------------
def read_params(path):
    """Flat 'key: value' YAML (as used for -params-file); comments and quotes stripped."""
    params = OrderedDict()
    if not path or not os.path.isfile(path):
        return params
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#") or ":" not in s:
                continue
            key, val = s.split(":", 1)
            val = re.sub(r"\s+#.*$", "", val).strip().strip("'\"")
            if val.lower() in ("true", "false"):
                val = val.lower() == "true"
            elif val.lower() in ("null", "~", ""):
                val = None
            params[key.strip()] = val
    return params


def scan_fasta(path, lengths=True):
    """[(name, description, length)] in file order. Uses a matching .fai when present (fast)."""
    fai = path + ".fai"
    if lengths and os.path.isfile(fai) and os.path.getmtime(fai) >= os.path.getmtime(path):
        seqs = []
        with open(fai) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                seqs.append((f[0], "", int(f[1])))
        return seqs, f"(lengths from {os.path.basename(fai)})"
    seqs, cur, bad = [], None, set()
    with open_any(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append(tuple(cur))
                h = line[1:].strip()
                parts = h.split(None, 1)
                cur = [parts[0] if parts else "", parts[1] if len(parts) > 1 else "", 0]
            elif cur is not None:
                s = line.strip()
                cur[2] += len(s)
                if lengths is not None and re.search(r"[^ACGTNacgtnRYKMSWBDHVrykmswbdhv*\-.]", s):
                    bad.add(cur[0])
    if cur:
        seqs.append(tuple(cur))
    note = f"(unexpected characters in: {short(bad)})" if bad else ""
    return seqs, note


def default_param(cfg, key):
    """Default value of a parameter in the pipeline's nextflow.config (quotes stripped), or None."""
    if not os.path.isfile(cfg):
        return None
    m = re.search(rf"^\s+{key}\s*=\s*['\"]?([^'\"\s]+)", open(cfg).read(), re.M)
    return m.group(1) if m else None


def read_alias(path, column):
    """Same rules as the pipeline's rename_chroms.py: every name on a line maps to the name in 'column'."""
    header, rows = None, []
    with open_any(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            if line.startswith("#"):
                if header is None:
                    header = line.lstrip("#").strip().split("\t") if "\t" in line else line.lstrip("#").split()
                continue
            rows.append([f.strip() for f in (line.rstrip("\n").split("\t") if "\t" in line else line.split())])
    if str(column).isdigit():
        idx = int(column) - 1
    elif header and column in header:
        idx = header.index(column)
    else:
        raise ValueError(f"column '{column}' not found in the alias table header {header}")
    mapping = {}
    for fields in rows:
        if idx >= len(fields) or not fields[idx]:
            continue
        for name in fields:
            if name:
                mapping[name] = fields[idx]
    return mapping


def apply_alias(names, mapping):
    renamed, unmapped, targets = [], [], {}
    for n in names:
        t = mapping.get(n, n)
        if n not in mapping and n not in set(mapping.values()):
            unmapped.append(n)
        renamed.append(t)
        targets.setdefault(t, []).append(n)
    collisions = {t: src for t, src in targets.items() if len(set(src)) > 1}
    return renamed, unmapped, collisions


def read_run_script(path, species):
    """Settings of the launch script: GENOME= / GTF= of the given species' block, and the top-level PARAMS_FILE,
    NF_CONFIGS, NF_PROFILE, SING_CACHE and MASTER_SHEET."""
    out = {}
    if not path or not os.path.isfile(path):
        return out
    text = open(path).read()
    m = re.search(r'"\$\{SPECIES\}" = "%s" \]; then(.*?)(?:\n\s*elif|\n\s*else|\n\s*fi)' % re.escape(species), text, re.S)
    block = m.group(1) if m else ""
    for key in ("GENOME", "GTF"):
        m = re.search(rf"^\s*{key}=['\"]([^'\"]+)['\"]", block, re.M)
        if m:
            out[key] = m.group(1)
    for key in ("PARAMS_FILE", "NF_PROFILE", "SING_CACHE", "MASTER_SHEET"):
        m = re.search(rf"^{key}=['\"]([^'\"]*)['\"]", text, re.M)
        if m:
            out[key] = m.group(1)
    m = re.search(r"^NF_CONFIGS=\((.*?)\)", text, re.M)
    if m:
        out["NF_CONFIGS"] = re.findall(r"['\"]([^'\"]+)['\"]", m.group(1))
    return out


def fs_type(path):
    """File-system type of the mount holding 'path' (from /proc/mounts), e.g. 'nfs4', 'beegfs'."""
    try:
        real = os.path.realpath(path)
        best, typ = "", "unknown"
        with open("/proc/mounts") as fh:
            for line in fh:
                f = line.split()
                if len(f) >= 3:
                    mnt = f[1].replace("\\040", " ")
                    if (real == mnt or real.startswith(mnt.rstrip("/") + "/")) and len(mnt) > len(best):
                        best, typ = mnt, f[2]
        return typ
    except OSError:
        return "unknown"


def bash(cmd, timeout=120):
    """Run a bash command (with the module system set up); return (exit code, stdout+stderr)."""
    try:
        r = subprocess.run(["bash", "-c", MODULE_INIT + "; " + cmd], capture_output=True, text=True, timeout=timeout)
        return r.returncode, (r.stdout + r.stderr).strip()
    except subprocess.TimeoutExpired:
        return 124, f"timed out after {timeout} s"


def strip_comments(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    return "\n".join(re.sub(r"(^|[^:'\"])//.*$", r"\1", l) for l in text.splitlines())


def to_gb(mem):
    m = re.match(r"\s*([\d.]+)\s*\.?\s*([KMGT]?B)", str(mem), re.I)
    if not m:
        return None
    return float(m.group(1)) * {"KB": 1e-6, "MB": 1e-3, "GB": 1, "TB": 1e3, "B": 1e-9}[m.group(2).upper()]


# ---------------------------------------------------------------------------------------------------------------
def check_pipeline_and_params(a, params, cfg, viral, exclude):
    section("1. Pipeline checkout and params file")
    known = set()
    if os.path.isfile(cfg):
        text = open(cfg).read()
        m = re.search(r"^params\s*\{(.*?)^\}", text, re.S | re.M)
        known = set(re.findall(r"^\s+(\w+)\s*=", m.group(1) if m else "", re.M))
        schema = os.path.join(a.pipeline, "nextflow_schema.json")
        if os.path.isfile(schema):      # some parameters (e.g. blacklist) are only declared in the schema
            def props(node):
                if isinstance(node, dict):
                    for k, v in node.items():
                        if k == "properties" and isinstance(v, dict):
                            known.update(v.keys())
                        props(v)
                elif isinstance(node, list):
                    for v in node:
                        props(v)
            props(json.load(open(schema)))
        # CONTIG_READ_STATS (viral + --exclude_contigs read table) replaced VIRAL_READ_STATS
        need = ["modules/local/combine_viral_genome.nf", "modules/local/contig_read_stats.nf",
                "bin/combine_viral_genome.py", "modules/local/bowtie2_index_check.nf",
                "assets/multiqc/contig_reads_header.txt"]
        missing = [f for f in need if not os.path.isfile(os.path.join(a.pipeline, f))]
        old = os.path.isfile(os.path.join(a.pipeline, "modules/local/viral_read_stats.nf"))
        if missing or "viral_fasta" not in known or "exclude_contigs" not in known:
            say("FAIL", f"{a.pipeline}/ is an older pipeline version (missing: {short(missing) or 'viral_fasta/exclude_contigs params'}"
                        f"{'; still has viral_read_stats.nf' if old else ''}); unpack the updated chipseq-2.1.0-modified.zip "
                        "into an empty folder and use that instead")
        else:
            say("PASS", f"{a.pipeline}/ has the current version (viral genomes + chrM/viral read table)")
            if old:
                say("WARN", f"{a.pipeline}/modules/local/viral_read_stats.nf is a leftover of the old version "
                            "(unzipping over the old folder keeps it); harmless, but unzip into an empty folder to be sure")
        unknown = [k for k in params if known and k not in known]
        if unknown:
            say("WARN", f"params-file keys the pipeline does not know (typo?): {short(unknown)}")
        elif params:
            say("PASS", f"all {len(params)} params-file keys are pipeline parameters")
    else:
        say("FAIL", f"pipeline checkout not found: {cfg} (set --pipeline)")

    # Every file or folder the params file names must exist (the pipeline only finds out when it reaches that step)
    paths = [(k, v) for k, v in params.items() if isinstance(v, str) and v.startswith("/")]
    absent = [f"{k}={v}" for k, v in paths if not os.path.exists(v)]
    if absent:
        for x in absent:
            say("FAIL", f"params file names a path that does not exist: {x}")
    elif paths:
        say("PASS", f"all {len(paths)} paths in the params file exist ({short([k for k, _ in paths], 6)})")

    # The viral / --exclude_contigs read table takes the total read count from the Bowtie2 logs: the pipeline stops
    # at start-up for any other aligner when either option is set
    aligner = params.get("aligner") or default_param(cfg, "aligner") or "bwa"
    if viral or exclude:
        say("PASS" if aligner == "bowtie2" else "FAIL",
            f"aligner '{aligner}'" + ("" if aligner == "bowtie2" else
            ": --viral_fasta / --exclude_contigs need 'aligner: bowtie2' in the params file (the pipeline stops otherwise)"))


# ---------------------------------------------------------------------------------------------------------------
def reference_checks(a, params, run, fasta, gtf, viral, alias_path, alias_col, exclude, blacklist, bt2_index):
    if not fasta or not gtf:
        say("FAIL", "host FASTA / GTF not known: give --fasta/--gtf, or GENOME=/GTF= for --species in the run script")
        return
    # ---- 2. host FASTA -------------------------------------------------------------------------------------------
    section("2. Host genome FASTA")
    if not os.access(fasta, os.R_OK):
        say("FAIL", f"cannot read {fasta}")
        return
    if os.path.basename(fasta).startswith("GCF_"):
        say("WARN", "this is the RefSeq (GCF_) FASTA, which has no mitochondrial sequence; use the GenBank (GCA_) "
                    "or UCSC hs1 FASTA to get chrM - and update GENOME= in run_chipseq_slurm.sh")
    print("      reading sequence names and lengths (a few minutes for a human genome) ...", flush=True)
    host, note = scan_fasta(fasta)
    names = [h[0] for h in host]
    lengths = {h[0]: h[2] for h in host}
    dups = sorted({n for n in names if names.count(n) > 1}) if len(names) < 5000 else []
    if dups:
        say("FAIL", f"duplicated host sequence names: {short(dups)}")
    say("PASS" if host else "FAIL", f"{len(host)} sequences, {sum(lengths.values()):,} bp {note}")
    mito = [h for h in host if h[2] == MITO_LEN or "mitochondr" in h[1].lower() or h[0] in ("chrM", "MT", "CP068254.1", "NC_012920.1")]
    if mito:
        say("PASS", f"mitochondrion present: {mito[0][0]} ({mito[0][2]:,} bp)")
    else:
        say("WARN" if not any(e in ("chrM", "MT") for e in exclude) else "FAIL",
            "no mitochondrial sequence (16,569 bp) in the host FASTA: mitochondrial reads cannot align to chrM")

    # ---- 3. chromosome alias ----------------------------------------------------------------------------------------
    section("3. Chromosome renaming (--chrom_alias)")
    mapping = {}
    final_host = names
    if alias_path:
        if not os.access(alias_path, os.R_OK):
            say("FAIL", f"cannot read alias table {alias_path}")
        else:
            try:
                mapping = read_alias(alias_path, alias_col)
            except ValueError as e:
                say("FAIL", str(e))
            if mapping:
                final_host, unmapped, coll = apply_alias(names, mapping)
                n_ren = sum(1 for n, f in zip(names, final_host) if n != f)
                if coll:
                    say("FAIL", f"different sequences would get the same name: {coll}")
                if n_ren == 0 and not set(names) & set(mapping.values()):
                    say("FAIL", "none of the host sequence names are in the alias table: wrong table or column?")
                else:
                    say("PASS", f"{n_ren} of {len(names)} sequences renamed, e.g. "
                                f"{', '.join(f'{n}->{f}' for n, f in list(zip(names, final_host))[:3])}")
                if unmapped:
                    say("WARN", f"{len(unmapped)} sequence(s) not in the alias table keep their names: {short(unmapped)}")
                if mito:
                    m_final = mapping.get(mito[0][0], mito[0][0])
                    say("PASS" if m_final == "chrM" else "WARN", f"mitochondrion will be named '{m_final}'")
    elif any(re.match(r"(CP|NC_|NT_|NW_|CM)\d", n) for n in names):
        say("WARN", "no --chrom_alias: sequences keep their accession names (e.g. CP068277.2) in every output")
    else:
        say("PASS", f"no --chrom_alias: sequence names used as they are ({short(names, 4)})")
    final_lengths = {f: lengths[n] for n, f in zip(names, final_host)}

    # ---- 4. same assembly as the RefSeq FASTA ------------------------------------------------------------------------
    section("4. Same assembly as the GTF's RefSeq genome")
    refseq = a.refseq_fasta
    if not refseq and gtf:
        cand = re.sub(r"\.gtf(\.gz)?$", ".fna", gtf)
        refseq = cand if os.path.isfile(cand) and os.path.abspath(cand) != os.path.abspath(fasta) else None
    if a.skip_refseq_compare or not refseq:
        say("WARN" if not a.skip_refseq_compare else "PASS",
            "RefSeq FASTA not compared (give --refseq-fasta to confirm identical chromosome lengths)"
            if not a.skip_refseq_compare else "comparison skipped (--skip-refseq-compare)")
    elif os.access(refseq, os.R_OK):
        print(f"      reading {os.path.basename(refseq)} ...", flush=True)
        ref, _ = scan_fasta(refseq)
        ref_final = {mapping.get(n, n): L for n, _, L in ref}
        diff = [c for c in ref_final if c in final_lengths and ref_final[c] != final_lengths[c]]
        absent = [c for c in ref_final if c not in final_lengths]
        if diff:
            say("FAIL", f"chromosome lengths differ from the RefSeq FASTA (different assembly?): {short(diff)}")
        elif absent:
            say("WARN", f"RefSeq sequences missing from the host FASTA after renaming: {short(absent)}")
        else:
            say("PASS", f"all {len(ref_final)} RefSeq chromosomes present with identical lengths "
                        f"(host FASTA adds: {short(set(final_lengths) - set(ref_final)) or 'nothing'})")
    else:
        say("WARN", f"cannot read {refseq}; lengths not compared")

    # ---- 5. GTF ------------------------------------------------------------------------------------------------------
    section("5. GTF annotation")
    if not os.access(gtf, os.R_OK):
        say("FAIL", f"cannot read {gtf}")
    else:
        maxend, nlines = {}, 0
        with open_any(gtf) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t", 5)
                if len(f) < 5:
                    continue
                nlines += 1
                try:
                    e = int(f[4])
                except ValueError:
                    continue
                if e > maxend.get(f[0], 0):
                    maxend[f[0]] = e
        g_final = {mapping.get(c, c): e for c, e in maxend.items()}
        missing = [c for c in g_final if c not in final_lengths]
        outside = [c for c, e in g_final.items() if c in final_lengths and e > final_lengths[c]]
        matched = len(g_final) - len(missing)
        if matched == 0:
            hint = (" - with a pre-built index and no --chrom_alias, use the renamed GTF from genome/renamed/ as well"
                    if bt2_index and not alias_path else "")
            say("FAIL", f"no GTF chromosome matches the renamed genome (GTF: {short(maxend)}){hint}")
        else:
            say("PASS", f"{nlines:,} GTF lines on {len(g_final)} chromosomes; {matched} match the renamed genome")
        if missing:
            say("WARN", f"GTF chromosomes not in the genome (their genes are ignored): {short(missing)}")
        if outside:
            say("FAIL", f"genes extend beyond the chromosome end (GTF from another assembly?): {short(outside)}")
        elif matched:
            say("PASS", "all genes lie within the chromosome lengths")
        if mito and mapping.get(mito[0][0], mito[0][0]) not in g_final:
            print("INFO  the GTF has no mitochondrial genes (expected for the RefSeq T2T GTF): chrM peaks will be annotated as intergenic")

    # ---- 6. viral FASTA --------------------------------------------------------------------------------------------
    section("6. Viral genomes (--viral_fasta)")
    vnames = []
    if not viral:
        say("WARN", "no viral_fasta set: the run will align to the host genome only")
    elif not os.access(viral, os.R_OK):
        say("FAIL", f"cannot read {viral}")
    elif not re.search(r"\.(fa|fasta|fna)(\.gz)?$", viral):
        say("FAIL", f"{viral}: the pipeline accepts .fa/.fasta/.fna (optionally .gz) file names only")
    else:
        vseqs, vnote = scan_fasta(viral, lengths=True)
        vnames = [v[0] for v in vseqs]
        if not vseqs:
            say("FAIL", f"{viral} contains no FASTA sequences")
        else:
            for n, d, L in vseqs:
                print(f"      {n:<20} {L:>9,} bp  {d[:70]}")
            dup = sorted({n for n in vnames if vnames.count(n) > 1})
            empty = [n for n, _, L in vseqs if L == 0]
            clash = [n for n in vnames if n in set(final_host) or n in set(names)]
            odd = [n for n in vnames if not re.fullmatch(r"[A-Za-z0-9_.|+\-]+", n)]
            small = [n for n, _, L in vseqs if 0 < L < 1000]
            if dup:
                say("FAIL", f"duplicated viral sequence names (first word of the header): {short(dup)}")
            if empty:
                say("FAIL", f"empty viral sequences: {short(empty)}")
            if clash:
                hint = (" - GENOME= points at the combined host + viral FASTA (kept by build_bowtie2_index.sh); "
                        "use the renamed host-only FASTA (without '.with_') and let --viral_fasta add the viruses"
                        if ".with_" in os.path.basename(fasta) or len(clash) == len(vnames) else "")
                say("FAIL", f"viral names already used by host sequences: {short(clash)}{hint}")
            if vnote:
                say("FAIL", f"viral FASTA {vnote}")
            if not (dup or empty or clash or vnote):
                say("PASS", f"{len(vseqs)} viral sequence(s), {sum(v[2] for v in vseqs):,} bp, unique names, no clash with host names")
            if odd:
                say("WARN", f"unusual characters in viral names (prefer letters, digits, . _ -): {short(odd)}")
            if small:
                say("WARN", f"very short viral sequences (< 1 kb; partial genome or wrong file?): {short(small)}")
            rna = [n for n, d, _ in vseqs if re.search(r"influenza|zika|dengue|coronavirus|sars|measles|vesicular", d, re.I)]
            if rna:
                print(f"INFO  {short(rna)} look like RNA-virus genomes: DNA ChIP should contain (almost) no reads from them")
            total = sum(final_lengths.values()) + sum(v[2] for v in vseqs)
            say("PASS" if total < 4_294_967_096 else "WARN",
                f"combined genome {total:,} bp: {'standard' if total < 4_294_967_096 else 'LARGE (.bt2l)'} Bowtie2 index")

    # ---- 7. exclude_contigs ---------------------------------------------------------------------------------------------
    section("7. Sequences to exclude (--exclude_contigs)")
    if not exclude:
        print("INFO  none set")
    else:
        allnames = set(final_host) | set(vnames)
        for e in exclude:
            say("PASS" if e in allnames else "FAIL",
                f"'{e}' found: left out of peaks/tracks, reads reported in merged_library/contig_reads/" if e in allnames else
                f"'{e}' is not a sequence of the final genome, so the pipeline will stop "
                f"(names are the final, renamed ones: {short(sorted(allnames), 6)})")
        overlap = [e for e in exclude if e in set(vnames)]
        if overlap:
            print(f"INFO  {short(overlap)} are viral sequences: they are excluded and reported anyway (type 'viral')")

    # ---- 8. blacklist ------------------------------------------------------------------------------------------------------
    section("8. Blacklist")
    if not blacklist:
        print("INFO  no blacklist set")
    elif not os.access(blacklist, os.R_OK):
        say("FAIL", f"cannot read {blacklist}")
    else:
        bad, chroms, n = [], set(), 0
        with open_any(blacklist) as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) < 3 or line.startswith(("#", "track", "browser")):
                    continue
                n += 1
                c = mapping.get(f[0], f[0])
                chroms.add(c)
                if c in final_lengths and int(f[2]) > final_lengths[c]:
                    bad.append(c)
        miss = [c for c in chroms if c not in final_lengths]
        say("FAIL" if chroms and not set(chroms) & set(final_lengths) else "PASS",
            f"{n} intervals on {len(chroms)} chromosomes; {len(chroms) - len(miss)} match the genome")
        if miss:
            say("WARN", f"blacklist chromosomes not in the genome (ignored): {short(miss)}")
        if bad:
            say("FAIL", f"blacklist intervals beyond chromosome ends (other assembly?): {short(set(bad))}")

    # ---- 9. pre-built Bowtie2 index -----------------------------------------------------------------------------------
    section("9. Pre-built Bowtie2 index")
    if not bt2_index:
        print("INFO  no --bowtie2_index: the combined index is built during the run (about 1-2 h for human)")
    else:
        if alias_path:
            say("FAIL", "--bowtie2_index cannot be combined with --chrom_alias (the pipeline stops): pass the renamed "
                        "FASTA from genome/renamed/ as --fasta and drop chrom_alias")
        inspect = [shutil.which("bowtie2-inspect")] if shutil.which("bowtie2-inspect") else None
        img = os.path.join(run.get("SING_CACHE", ""), "depot.galaxyproject.org-singularity-bowtie2-2.5.2--py39h6fed5c7_0.img")
        if not inspect and shutil.which("singularity") and os.path.isfile(img) and os.path.isdir(bt2_index):
            # same image the pipeline uses; real path bound because the cluster paths are symlinks
            inspect = ["singularity", "exec", "-B", os.path.realpath(bt2_index), img, "bowtie2-inspect"]
            bt2_index = os.path.realpath(bt2_index)
        if not inspect:
            say("WARN", "bowtie2-inspect not found (not on PATH; no 'singularity' + cached Bowtie2 image): index contents not "
                        "checked here (the pipeline checks them before aligning; run 'module load singularity' first)")
        else:
            idx = None
            for root, _, files in os.walk(bt2_index):
                for f in files:
                    if f.endswith((".rev.1.bt2", ".rev.1.bt2l")):
                        idx = os.path.join(root, re.sub(r"\.rev\.1\.bt2l?$", "", f))
            if not idx:
                say("FAIL", f"no Bowtie2 index files in {bt2_index}")
            else:
                out = subprocess.run(inspect + ["-n", idx], capture_output=True, text=True)
                inames = {l.split()[0] for l in out.stdout.splitlines() if l.strip()}
                if out.returncode != 0 or not inames:
                    say("FAIL", f"bowtie2-inspect could not read {idx}: {out.stderr.strip()[:300]}")
                else:
                    need = set(final_host) | set(vnames)
                    lack, extra = need - inames, inames - need
                    say("FAIL" if lack else "PASS",
                        f"index {os.path.basename(idx)} lacks {len(lack)} sequence(s): {short(sorted(lack))}" if lack else
                        f"index {os.path.basename(idx)} contains all {len(need)} host + viral sequences")
                    if extra:
                        # The pipeline does not catch this: reads on these sequences would be dropped by the filter
                        # without being counted in the viral / chrM read table
                        say("FAIL", f"index has {len(extra)} sequence(s) the run's genome does not: {short(sorted(extra))}"
                                    + (" - looks like viral genomes: set viral_fasta to the FASTA the index was built with"
                                       if not viral else " - index built from a different viral FASTA?"))


# ---------------------------------------------------------------------------------------------------------------
def config_checks(a, configs, profile, params):
    """Returns (partition, resourceLimits cpus, resourceLimits memory in GB, singularity cacheDir) for later sections."""
    section("10. Nextflow configuration")
    info = {"queue": None, "rl_cpus": None, "rl_mem": None, "cache": None}
    if not configs:
        say("FAIL", "no config file given (--config, or NF_CONFIGS in the run script): every step would run in the head job")
        return info
    texts = OrderedDict()
    for c in configs:
        if not os.path.isfile(c):
            say("FAIL", f"config file not found: {c}")
        else:
            texts[c] = strip_comments(open(c).read())
    if not texts:
        return info
    allt = "\n".join(texts.values())
    print(f"      config files, in order: {', '.join(texts)}")

    # executor and partition (--partition)
    ex = re.findall(r"^\s*executor\s*=\s*['\"](\w+)['\"]", allt, re.M)
    say("PASS" if "slurm" in ex else "FAIL",
        "process executor = 'slurm'" if "slurm" in ex else
        "no config sets executor = 'slurm': every step would run inside the head job (put nextflow-slurm.config first)")
    q = re.findall(r"^\s*queue\s*=\s*['\"]([^'\"]+)['\"]", allt, re.M)
    info["queue"] = q[-1] if q else None
    say("PASS" if q else "FAIL", f"partition (queue) = '{q[-1]}'" if q else "no queue set: jobs are submitted without --partition")

    # --ntasks and --cpus-per-task on every job: Nextflow's Slurm executor never writes --ntasks, and writes -c only
    # when a step has cpus > 1. A step's own clusterOptions replaces the general one, so each must carry both.
    opts = re.findall(r"^\s*clusterOptions\s*=\s*(.+)$", allt, re.M)
    if not opts:
        say("FAIL", "no clusterOptions: jobs are submitted without --ntasks")
    for o in opts:
        miss = [f for f, p in (("--ntasks", r"--ntasks|(^|[\s'\"])-n[\s=]"), ("--cpus-per-task", r"--cpus-per-task|(^|[\s'\"])-c[\s=]"))
                if not re.search(p, o)]
        if miss:
            say("FAIL", f"clusterOptions lacks {' and '.join(miss)}: {o.strip()[:110]}"
                + ("  -> add --cpus-per-task=${task.cpus} (as a closure: clusterOptions = { \"--ntasks=1 --cpus-per-task=${task.cpus} ...\" })"
                   if "--cpus-per-task" in miss else ""))
        else:
            say("PASS", f"clusterOptions has --ntasks and --cpus-per-task: {o.strip()[:90]}")

    # no time limits anywhere (no 'time' directive with a value; resourceLimits without time)
    timed = [(c, l.strip()) for c, t in texts.items() for l in t.splitlines()
             if re.search(r"(^|[\s{;])time\s*=\s*(?!null\b)\S", l)]
    for c, l in timed:
        say("FAIL", f"{c}: time limit set ({l}); remove it (no walltime on this cluster)")
    clears = re.search(r"withName\s*:\s*['\"]\.\*['\"]\s*\{[^}]*\btime\s*=\s*null", allt, re.S)
    base = os.path.join(a.pipeline, "conf", "base.config")
    base_has_time = os.path.isfile(base) and re.search(r"^\s*time\s*=", strip_comments(open(base).read()), re.M)
    if base_has_time:
        say("PASS" if clears else "FAIL",
            "the pipeline's time labels (conf/base.config) are cleared by withName: '.*' { time = null }" if clears else
            "conf/base.config sets time limits and no config clears them: add  withName: '.*' { time = null }  to process {}")
    elif not timed:
        say("PASS", "no time limits set")
    rl = re.search(r"resourceLimits\s*=\s*\[([^\]]*)\]", allt)
    if rl:
        body = rl.group(1)
        if re.search(r"\btime\s*:", body):
            say("FAIL", f"resourceLimits contains a time key: [{body.strip()}]")
        mc = re.search(r"cpus\s*:\s*(\d+)", body)
        mm = re.search(r"memory\s*:\s*['\"]?([\d.]+\s*\.?\s*[KMGT]?B)", body, re.I)
        info["rl_cpus"] = int(mc.group(1)) if mc else None
        info["rl_mem"] = to_gb(mm.group(1)) if mm else None
        say("PASS", f"resourceLimits = [{body.strip()}]")
    else:
        say("WARN", "no resourceLimits: a step asking for more than the largest node would wait in the queue forever")

    # Singularity: loaded in every task, never 'apptainer', cache not on NFS
    bs = re.findall(r"^\s*beforeScript\s*=\s*(.+)$", allt, re.M)
    good = [b for b in bs if "module load singularity" in b]
    say("PASS" if good else "FAIL", "beforeScript runs 'module load singularity'" if good else
        "no beforeScript with 'module load singularity': tasks start without Singularity")
    if re.search(r"apptainer", allt, re.I):
        say("FAIL", "'apptainer' appears in the config: this cluster only has the 'singularity' command and singularity {} scope")
    cd = re.findall(r"^\s*cacheDir\s*=\s*['\"]([^'\"]+)['\"]", allt, re.M)
    if cd:
        info["cache"] = cd[-1]
        t = fs_type(cd[-1]) if os.path.exists(cd[-1]) else "missing"
        if t == "missing":
            say("FAIL", f"singularity.cacheDir does not exist: {cd[-1]}")
        elif t.startswith("nfs"):
            say("FAIL", f"singularity.cacheDir is on NFS ({t}, no file locking): {cd[-1]}")
        else:
            say("PASS", f"singularity.cacheDir {cd[-1]} ({t})")

    # The same settings as Nextflow resolves them (all -c files on top of the pipeline's own config)
    if not os.path.isdir(a.pipeline):
        return info
    cargs = " ".join(f"-c '{os.path.abspath(c)}'" for c in texts)
    prof = f"-profile '{profile}'" if profile else ""
    rc, out = bash(f"(command -v nextflow >/dev/null || module load nextflow) >/dev/null 2>&1; "
                   f"nextflow {cargs} config '{os.path.abspath(a.pipeline)}' {prof} -o flat", timeout=300)
    if rc != 0 or "process." not in out:
        say("WARN", f"'nextflow config' did not run, so the resolved config was not checked: {out.strip().splitlines()[-1][:150] if out.strip() else rc}")
        return info
    flat = {}
    for l in out.splitlines():
        m = re.match(r"^([\w.$'\":*\-\[\]|()\\]+)\s*=\s*(.*)$", l)
        if m:
            flat[m.group(1)] = m.group(2).strip()
    g = lambda k: flat.get(k, "").strip("'\"")
    print(f"      resolved with: nextflow {' '.join('-c ' + c for c in texts)} config {a.pipeline} {prof} -o flat")
    say("PASS" if g("process.executor") == "slurm" else "FAIL", f"resolved process.executor = {g('process.executor') or '(not set)'}")
    say("PASS" if g("process.queue") else "FAIL", f"resolved process.queue = {g('process.queue') or '(not set)'}")
    for k in ("process.cpus", "process.memory"):
        say("PASS" if g(k) else "FAIL", f"resolved default {k} = {g(k) or '(not set: --mem / -c would be missing for some steps)'}")
    tv = {k: v for k, v in flat.items() if re.search(r"(^|\.)time$", k) and v.strip() not in ("null", "")}
    nulls = [k for k, v in flat.items() if re.search(r"withName:\.\*['\"]?\.time$", k.replace("'", "")) and v.strip() == "null"]
    if tv and not nulls:
        say("FAIL", f"resolved config still sets time limits: {short([f'{k}={v}' for k, v in tv.items()], 4)}")
    elif tv:
        say("PASS", f"{len(tv)} pipeline time settings are overridden by withName: '.*' {{ time = null }}")
    if profile:
        say("PASS" if g("singularity.enabled") == "true" else "WARN",
            f"profile '{profile}': singularity.enabled = {g('singularity.enabled') or '(not set)'}")
    return info


# ---------------------------------------------------------------------------------------------------------------
def slurm_checks(a, info, launch):
    section("11. Slurm and cluster")
    for c in ("sbatch", "squeue", "scancel", "sacct", "sinfo"):
        say("PASS" if shutil.which(c) else "FAIL", f"'{c}' {'available' if shutil.which(c) else 'not found'} on {os.uname().nodename}")
    print(f"INFO  running {'inside Slurm job ' + os.environ['SLURM_JOB_ID'] if os.environ.get('SLURM_JOB_ID') else 'outside a Slurm job (login node?)'}")

    # launch directory: Nextflow's .nextflow/ history and work/ need file locking -> not NFS
    t = fs_type(launch)
    say("FAIL" if t.startswith("nfs") else "PASS", f"launch directory {launch} is on {t}"
        + (": NFS has no file locking - launch from BeeGFS" if t.startswith("nfs") else ""))
    lk = os.path.join(launch, ".preflight_lock_test")
    try:
        with open(lk, "w") as fh:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
            fcntl.flock(fh, fcntl.LOCK_UN)
        say("PASS", "file locking works in the launch directory")
    except OSError as e:
        say("FAIL", f"file locking fails in the launch directory: {e}")
    finally:
        if os.path.exists(lk):
            os.remove(lk)

    rc, out = bash("module load singularity >/dev/null 2>&1 && singularity --version")
    say("PASS" if rc == 0 else "FAIL", f"this job: 'module load singularity' works ({out.splitlines()[-1] if out else ''})"
        if rc == 0 else f"this job: 'module load singularity' fails: {out[-150:]}")
    rc, out = bash("(command -v nextflow >/dev/null || module load nextflow) >/dev/null 2>&1 && nextflow -version 2>&1 | grep -m1 -i version")
    say("PASS" if rc == 0 else "WARN", f"nextflow available: {out.strip()}" if rc == 0 else "nextflow not found via PATH or 'module load nextflow'")

    q = info.get("queue") or "defq"
    if shutil.which("sinfo"):
        rc, out = bash(f"sinfo -p '{q}' -h -o '%c %m %D'")
        nodes = [l.split() for l in out.splitlines() if len(l.split()) == 3 and l.split()[0].isdigit()]
        if nodes:
            cpu = max(int(n[0]) for n in nodes)
            mem = max(int(re.sub(r"\D", "", n[1]) or 0) for n in nodes) / 1024
            print(f"INFO  partition {q}: largest node {cpu} CPUs, {mem:.0f} GB (node types: {'; '.join(' '.join(n) for n in nodes)})")
            if info.get("rl_cpus"):
                say("PASS" if info["rl_cpus"] <= cpu else "FAIL", f"resourceLimits cpus {info['rl_cpus']} vs largest {q} node {cpu}")
            if info.get("rl_mem"):
                say("PASS" if info["rl_mem"] <= mem else "FAIL", f"resourceLimits memory {info['rl_mem']:.0f} GB vs largest {q} node {mem:.0f} GB")
        else:
            say("WARN", f"sinfo shows no nodes for partition '{q}': {out[:150]}")
        user = os.environ.get("USER") or ""
        rc, out = bash(f"sacctmgr -n -P show assoc user='{user}' format=Partition,MaxJobs,MaxSubmit,GrpTRES")
        print("INFO  your association limits (Partition|MaxJobs|MaxSubmit|GrpTRES): " + ("; ".join(out.splitlines()[:5]) or "none listed"))

    if a.skip_slurm_jobs:
        print("INFO  --skip-slurm-jobs: no test jobs submitted")
        return
    if not shutil.which("sbatch"):
        return
    # A job submitted by this job (as the Nextflow head job does) must start, load Singularity and write to the launch dir
    os.makedirs(os.path.join(launch, "logs"), exist_ok=True)
    wrap = MODULE_INIT + '; module load singularity && singularity --version; echo "child on $(hostname)"; echo CHILD_DONE'
    r = subprocess.run(["sbatch", "--parsable", "-p", q, "-n", "1", "-c", "1", "--mem=1G", "-J", "chipseq_preflight_child",
                        "-o", os.path.join(launch, "logs", "preflight_child_%j.out"), "--wrap", wrap],
                       capture_output=True, text=True)
    jid = r.stdout.strip().split(";")[0]
    if r.returncode != 0 or not jid.isdigit():
        say("FAIL", f"cannot submit a job from here: {(r.stderr or r.stdout).strip()[:200]}")
        return
    say("PASS", f"submitted a test job ({jid}) with -p {q} -n 1 -c 1 --mem=1G")
    rq = subprocess.run(["squeue", "-h", "-j", jid], capture_output=True, text=True)
    say("PASS" if rq.returncode == 0 else "FAIL", "squeue can query it" if rq.returncode == 0 else f"squeue cannot query it: {rq.stderr.strip()}")
    state = ""
    for _ in range(48):                      # up to ~8 minutes: it may wait in the queue
        rs = subprocess.run(["sacct", "-n", "-X", "-j", jid, "-o", "State"], capture_output=True, text=True)
        state = (rs.stdout.split() or [""])[0]
        if re.match(r"COMPLETED|FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL", state):
            break
        time.sleep(10)
    log = os.path.join(launch, "logs", f"preflight_child_{jid}.out")
    text = open(log).read() if os.path.isfile(log) else ""
    if "CHILD_DONE" in text:
        node = re.search(r"child on (\S+)", text)
        ver = re.search(r"^singularity.*version.*$|^singularity-ce.*$", text, re.M | re.I)
        say("PASS", f"test job ran on {node.group(1) if node else '?'} and wrote its log to the launch directory")
        say("PASS" if ver else "FAIL", f"test job: 'module load singularity' works ({ver.group(0) if ver else ''})" if ver else
            f"test job: 'module load singularity' failed (see {log})")
    else:
        say("WARN", f"test job did not finish within 8 minutes (state: {state or 'unknown'}); check {log} later")
    r2 = subprocess.run(["sbatch", "--parsable", "-p", q, "-n", "1", "-c", "1", "--mem=100M", "-J", "chipseq_preflight_cancel",
                         "-o", "/dev/null", "--wrap", "sleep 600"], capture_output=True, text=True)
    j2 = r2.stdout.strip().split(";")[0]
    ok = j2.isdigit() and subprocess.run(["scancel", j2], capture_output=True).returncode == 0
    say("PASS" if ok else "FAIL", "scancel can cancel a job submitted from here (run_chipseq_slurm.sh relies on it)" if ok else
        f"could not submit/cancel a second test job: {(r2.stderr or r2.stdout).strip()[:150]}")


# ---------------------------------------------------------------------------------------------------------------
def environment_checks(a, run, info, launch):
    section("12. Environment")
    pre = "prefetch_singularity_images.sh"
    if os.path.isfile(pre):
        env = dict(os.environ, PIPELINE_DIR=a.pipeline)
        cache = info.get("cache") or run.get("SING_CACHE")
        if cache:
            env["CACHE_DIR"] = cache
        r = subprocess.run(["bash", pre, "--check"], capture_output=True, text=True, env=env)
        say("PASS" if r.returncode == 0 else "WARN",
            r.stdout.strip().splitlines()[0] if r.stdout.strip() else (r.stderr.strip() or "image check failed"))
    else:
        print(f"INFO  {pre} not found: Singularity image cache not checked")
    free = shutil.disk_usage(launch).free / 1e9
    say("PASS" if free > 200 else "WARN", f"{free:,.0f} GB free in the launch directory "
        f"(a human combined index needs ~4 GB; each batch's work directory can reach 100+ GB)")


# ---------------------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--params", help="params file (default: PARAMS_FILE in the run script, else nextflow-params.yml)")
    ap.add_argument("--config", action="append", help="Nextflow config file; repeat in run order "
                                                      "(default: NF_CONFIGS in the run script)")
    ap.add_argument("--profile", help="Nextflow profile (default: NF_PROFILE in the run script)")
    ap.add_argument("--run-script", default="run_chipseq_slurm.sh", help="launch script to read defaults from")
    ap.add_argument("--species", default="Human", help="species block of the run script for GENOME/GTF (default Human)")
    ap.add_argument("--pipeline", default="chipseq", help="local pipeline checkout (default ./chipseq)")
    ap.add_argument("--fasta", help="host genome FASTA (default: GENOME= in the run script)")
    ap.add_argument("--gtf", help="GTF (default: GTF= in the run script)")
    ap.add_argument("--viral-fasta", help="viral FASTA (default: viral_fasta in the params file)")
    ap.add_argument("--refseq-fasta", help="RefSeq FASTA the GTF belongs to, to confirm identical chromosome lengths "
                                           "(default: the GCF_* FASTA next to the GTF, if present)")
    ap.add_argument("--skip-refseq-compare", action="store_true", help="do not read the RefSeq FASTA")
    ap.add_argument("--skip-reference", action="store_true", help="skip sections 2-9 (reading the genome takes minutes)")
    ap.add_argument("--skip-slurm-jobs", action="store_true", help="do not submit the two test jobs in section 11")
    a = ap.parse_args()

    launch = os.getcwd()
    run = read_run_script(a.run_script, a.species)
    params_path = a.params or run.get("PARAMS_FILE") or "nextflow-params.yml"
    configs = a.config or run.get("NF_CONFIGS") or []
    profile = a.profile if a.profile is not None else run.get("NF_PROFILE")
    params = read_params(params_path)
    fasta = a.fasta or run.get("GENOME") or params.get("fasta")
    gtf = a.gtf or run.get("GTF") or params.get("gtf")
    viral = a.viral_fasta or params.get("viral_fasta")
    alias_path = params.get("chrom_alias")
    alias_col = params.get("chrom_alias_column") or "ucsc"
    exclude = [x.strip() for x in str(params.get("exclude_contigs") or "").split(",") if x.strip()]
    blacklist = params.get("blacklist")
    bt2_index = params.get("bowtie2_index")
    cfg = os.path.join(a.pipeline, "nextflow.config")

    print(f"Pre-flight on {os.uname().nodename} in {launch} ({time.strftime('%Y-%m-%d %H:%M')})")
    print(f"  params file : {params_path if params else params_path + ' (NOT FOUND)'}")
    print(f"  config files: {', '.join(configs) or '-'}   profile: {profile or '-'}")
    print(f"  run script  : {a.run_script if run else a.run_script + ' (not found)'}   species: {a.species}")
    print(f"  host FASTA  : {fasta}\n  GTF         : {gtf}\n  viral FASTA : {viral}")
    print(f"  chrom_alias : {alias_path} (column '{alias_col}')\n  exclude     : {', '.join(exclude) or '-'}")
    if not params:
        say("FAIL", f"params file not found or empty: {params_path}")

    check_pipeline_and_params(a, params, cfg, viral, exclude)
    if a.skip_reference:
        print("\nINFO  --skip-reference: sections 2-9 skipped")
    else:
        reference_checks(a, params, run, fasta, gtf, viral, alias_path, alias_col, exclude, blacklist, bt2_index)
    info = config_checks(a, configs, profile, params)
    slurm_checks(a, info, launch)
    environment_checks(a, run, info, launch)
    finish()


def finish():
    print(f"\nSUMMARY: {RESULTS['PASS']} passed, {RESULTS['WARN']} warnings, {RESULTS['FAIL']} failed")
    print("=> Ready to run." if RESULTS["FAIL"] == 0 else "=> Fix the FAIL lines before running the pipeline.")
    sys.exit(1 if RESULTS["FAIL"] else 0)


if __name__ == "__main__":
    main()
