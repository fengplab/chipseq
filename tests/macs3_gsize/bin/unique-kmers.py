#!/bin/bash
# Stand-in for khmer's unique-kmers.py (test only): writes a report with a fixed k-mer count.
set -euo pipefail
if [ "${1:-}" = "--version" ]; then echo "khmer 3.0.0a3 (stand-in)"; exit 0; fi
report=""
while [ $# -gt 0 ]; do case "$1" in -R) report=$2; shift ;; esac; shift; done
printf 'Estimated number of unique 50-mers in input: 1000000\nnumber of unique k-mers: \t1000000\n' > "${report:?-R not given}"
