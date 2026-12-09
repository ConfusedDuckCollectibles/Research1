#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ "$#" -gt 0 ]; then
    python3 check.py "$1" | diff -u results.txt -
else
    file=$(mktemp)
    trap 'rm -f "$file"' EXIT HUP INT TERM
    curl -fsSL https://data.desi.lbl.gov/public/papers/c3/lrg_xcorr_2023/v1/redshift_dist/extended_lrg_pz_dndz_iron_v0.4_dz_0.02.txt -o "$file"
    python3 check.py "$file" | diff -u results.txt -
fi
echo "FRB foreground-tail check matches."
