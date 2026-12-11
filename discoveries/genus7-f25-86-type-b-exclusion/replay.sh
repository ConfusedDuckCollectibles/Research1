#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
REF=$PWD
D=$(mktemp -d)
trap 'rm -rf -- "$D"' EXIT
cp -- "$REF"/*.py "$REF"/*.cpp "$D"/
cd "$D"
j=${JOBS:-3}
cpu=()
if grep -qw bmi2 /proc/cpuinfo 2>/dev/null; then cpu+=(-mbmi2); fi
"${CXX:-g++}" -std=c++20 -O3 "${cpu[@]}" class7-scan.cpp -o primary
"${CXX:-g++}" -std=c++20 -O3 horizontal.cpp -o secondary
"${CXX:-g++}" -std=c++20 -O3 crosscheck.cpp -o crosscheck
python3 class7-eval.py
python3 class7-bundle.py
python3 class6-endomorphism.py
python3 class6-eval.py
python3 class7-singularity.py
python3 class6-singularity.py
python3 horizontal.py
printf '%s\n' c7-??-jets.bin d6-??-jets.bin | xargs -P "$j" -I{} bash -ec '
  f=$1; a=${f%-jets.bin}
  ./primary "$a.bin" > "$a.vhits" 2>"$a.vtotal"
  ./secondary "$a-horizontal.bin" > "$a.hhits" 2>"$a.htotal"
  ./crosscheck "$f" "$a.vhits" > "$a.vcommon" 2>"$a.v"
  ./crosscheck "$f" "$a.hhits" h > "$a.hcommon" 2>"$a.h"
  # Different normalized charts: canonicalize to first nonzero coefficient.
  python3 normalize-common.py "$a"
' _ {}
python3 summarize.py
cmp summary.csv "$REF"/summary.csv
