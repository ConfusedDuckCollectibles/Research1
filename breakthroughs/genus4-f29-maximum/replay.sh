#!/usr/bin/env bash
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
python "$src/weil_and_witness.py"
python "$src/cm.py"
python "$src/hermitian.py"
cxx=${CXX:-c++}
for f in q29 g2 ext; do "$cxx" -O3 -std=c++17 "$src/$f.cpp" -o "$f"; done
./q29 > candidates.txt
python "$src/filter.py"
./g2 | ./ext > g2ext.out
python "$src/orbits.py"
python "$src/covers.py"
python "$src/covers.py" alternate
