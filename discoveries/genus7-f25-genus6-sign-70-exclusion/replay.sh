#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
pin=ca2bb7885893f0f63b1b142363193c55cc89a92a
curl -fLsS --retry 2 "https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/$pin/discoveries/genus7-f25-genus4-sign-cover-census/cover.cpp" -o cover.cpp
cp "$here"/{high.cpp,poly.hpp,profile.cpp,screen.py,match.py,ray6.cpp,verify.py} .
threads="${OMP_NUM_THREADS:-6}"
export OMP_NUM_THREADS="$threads"
for f in high profile ray6; do "${CXX:-c++}" -O3 -march=native -fopenmp -std=c++20 "$f.cpp" -o "$f"; done
"${CXX:-c++}" -O3 -march=native -fopenmp -std=c++20 -DNS=3 -DREVERSE high.cpp -o high2
python3 screen.py > formal.out &
a=$!
./high > high.out
./high2 > high2.out
wait "$a"
./profile < high.out > profile.out
python3 match.py formal.out profile.out > matched.out
./ray6 4591 420 < matched.out > ray6.out
./ray6 5713 520 < matched.out > alt.out
python3 verify.py high.out high2.out ray6.out alt.out > result.txt
diff -u "$here/results.txt" result.txt
cat result.txt
