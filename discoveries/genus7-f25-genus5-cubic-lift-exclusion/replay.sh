#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
base=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1
for f in glues.py cover.cpp smooth.hpp; do
  curl -fLsS --retry 2 "$base/ca2bb7885893f0f63b1b142363193c55cc89a92a/discoveries/genus7-f25-genus4-sign-cover-census/$f" -o "$f"
done
for f in fast.py targets.py extend5.cpp ray5.cpp; do
  curl -fLsS --retry 2 "$base/88d3c0c99396b844e7efd2c8d621bf9543121c8a/discoveries/genus7-f25-genus5-sign-54-required/$f" -o "$f"
done
cp "$here"/{cover54.cpp,orbits54.cpp,summarize.py} .
cp cover54.cpp cover5.cpp
python3 fast.py A 2 sturm 54 >full.out
{ head -1 full.out; grep '^[(]1, -22,' full.out; } >formal.out
python3 glues.py formal.out >glue.out
python3 targets.py glue.out
for f in cover54 orbits54 extend5 ray5; do
  "${CXX:-g++}" -O3 -march=native -fopenmp -std=c++20 "$f.cpp" -o "$f"
done
threads="${OMP_NUM_THREADS:-8}"
for i in 0 1; do
  OMP_NUM_THREADS="$threads" ./cover54 "$i" 54 >"cover$i.out"
  ./orbits54 "$i" <"cover$i.out" >"main-canon$i.out"
done
cat main-canon?.out | OMP_NUM_THREADS="$threads" ./extend5 >main-extended.out
OMP_NUM_THREADS="$threads" ./ray5 4591 80 <main-extended.out >main-ray.out
python3 summarize.py main >results.csv
diff -u "$here/results.csv" results.csv
cat results.csv
if [[ "${1:-}" == "--double" ]]; then
  for i in 0 1; do ./orbits54 "$i" linear <"cover$i.out" >"alt-canon$i.out"; done
  cat alt-canon?.out | OMP_NUM_THREADS="$threads" ./extend5 >alt-extended.out
  OMP_NUM_THREADS="$threads" ./ray5 5713 100 <alt-extended.out >alt-ray.out
  python3 summarize.py alt >alternate.csv
  diff -u "$here/alternate.csv" alternate.csv
  echo "Alternate relation set and less aggressive symmetry quotient also exclude all lifts." >&2
fi
