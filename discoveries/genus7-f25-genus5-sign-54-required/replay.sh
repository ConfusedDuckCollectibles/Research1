#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
pin=ca2bb7885893f0f63b1b142363193c55cc89a92a
root="https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/$pin/discoveries/genus7-f25-genus4-sign-cover-census"
for f in glues.py cover.cpp smooth.hpp; do curl -fLsS --retry 2 "$root/$f" -o "$f"; done
cp "$here"/{cover5.cpp,extend5.cpp,ray5.cpp,fast.py,targets.py,results.py} .
read -r minimum <"$here/minimum.txt"
python3 fast.py A 2 sturm "$minimum" >formal.out
python3 glues.py formal.out >glue.out
python3 targets.py glue.out
for f in cover5 extend5 ray5; do "${CXX:-g++}" -O3 -march=native -fopenmp -std=c++20 "$f.cpp" -o "$f"; done
threads="${OMP_NUM_THREADS:-8}"
OMP_NUM_THREADS="$threads" ./cover5 0 "$minimum" >covers0.out
OMP_NUM_THREADS="$threads" ./cover5 1 "$minimum" >covers1.out
cat covers?.out | OMP_NUM_THREADS="$threads" ./extend5 >higher.out
awk '$5>=60' higher.out | OMP_NUM_THREADS="$threads" ./ray5 4591 240 >ray-upper.out
awk '$5==57' higher.out | OMP_NUM_THREADS="$threads" ./ray5 4591 80 >ray-lower.out
python3 results.py "$minimum" ray-upper.out ray-lower.out >results.csv
diff -u "$here/results.csv" results.csv
cat results.csv
if [[ "${1:-}" == "--double" ]]; then
  awk '$5>=60' higher.out | OMP_NUM_THREADS="$threads" ./ray5 5713 270 >alt-upper.out
  awk '$5==57' higher.out | OMP_NUM_THREADS="$threads" ./ray5 5713 100 >alt-lower.out
  python3 results.py "$minimum" alt-upper.out alt-lower.out >alternate.csv
  cmp alternate.csv results.csv
  echo "Alternative reciprocity relation sets agree." >&2
fi
