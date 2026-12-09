#!/bin/sh
set -eu
cd "$(dirname "$0")"
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT HUP INT TERM
python3 check-ramified.py >"$build/arithmetic"
cmp "$build/arithmetic" ramified-results.txt
cp ../genus7-f25-88-exclusion/principal.txt "$build/"
"${CXX:-g++}" -O3 -fopenmp -std=c++20 ramified-min.cpp -o "$build/run"
for class in 0 1 2 3 4 5 6 7; do
  (cd "$build"; OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} ./run 6 "$class")
done >"$build/lattice"
cmp "$build/lattice" ramified-min.out
echo "Cubic obstruction and ramified lattice census agree."
