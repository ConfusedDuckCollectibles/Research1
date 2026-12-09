#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
pin=ca2bb7885893f0f63b1b142363193c55cc89a92a
curl -fLsS --retry 2 "https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/$pin/discoveries/genus7-f25-genus4-sign-cover-census/cover.cpp" -o cover.cpp
cp "$here"/{high.cpp,poly.hpp,profile.cpp,screen.py,match.py,direct.cpp,orbit.py,ray6.cpp,verify.py} .
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}"
for f in high profile direct ray6; do "${CXX:-c++}" -O3 -fopenmp -std=c++20 "$f.cpp" -o "$f"; done
"${CXX:-c++}" -O3 -fopenmp -std=c++20 -DNS=3 -DREVERSE high.cpp -o high2
python3 screen.py > formal.out 2> formal.txt &
a=$!
./high > high.out
./high2 > high2.out
wait "$a"
python3 match.py formal.out
./profile < high.out > profile.out
./direct --degree-two < high.out > direct-early.out
cut -d';' -f2 profile.out | cut -c2- | cmp - direct-early.out
python3 match.py formal.out profile.out > matched.out 2> match-summary.txt
python3 orbit.py matched.out > orbits.out 2> orbit-summary.txt
./direct < orbits.out > direct.txt
./ray6 4591 420 < orbits.out > ray.out
./ray6 5713 520 < orbits.out > alt.out
{
 cat formal.txt match-summary.txt orbit-summary.txt direct.txt
 python3 verify.py high.out high2.out orbits.out ray.out alt.out
} > results.txt
diff -u "$here/results.txt" results.txt
cat results.txt
