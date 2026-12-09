#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
pin=ca2bb7885893f0f63b1b142363193c55cc89a92a
curl -fLsS --retry 2 "https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/$pin/discoveries/genus7-f25-genus4-sign-cover-census/cover.cpp" -o cover.cpp
cp "$here"/{high.cpp,poly.hpp,profile.cpp,screen.py,match.py,enumerate.cpp,direct.cpp,orbit.py,ray6.cpp,rayfast.cpp,compare.py,verify.py} .
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}"
cc() { "${CXX:-c++}" -O3 -fopenmp -std=c++20 "$@"; }
for f in profile direct ray6 rayfast enumerate; do cc "$f.cpp" -o "$f"; done
cc high.cpp -DMAXBAD=4 -DMINBAD=4 -o high
cc high.cpp -DMAXBAD=4 -DMINBAD=4 -DREVERSE -DNS=3 -DAUX=6 -o high2
( ./enumerate 22 > real.out 2> enumerate.txt && python3 screen.py real.out > formal.out 2> screen.txt ) &
a=$!
./high > high.out
./high2 > high2.out
wait "$a"
python3 match.py formal.out 2> /dev/null
./profile < high.out > profile.out
./direct --degree-two < high.out > direct-early.out
cut -d';' -f2 profile.out | cut -c2- | cmp - direct-early.out
python3 match.py formal.out profile.out > matched.out 2> match.txt
python3 orbit.py matched.out > orbits.out 2> orbit.txt
./direct < orbits.out > direct.txt
./rayfast 4591 170 < orbits.out > ray170.out
./rayfast 5713 125 < orbits.out > ray125.out
if [ "${FULL_SCALAR:-1}" = 1 ]; then
  ./ray6 5713 125 < orbits.out > scalar125.out
  LC_ALL=C sort scalar125.out > scalar.sorted
  LC_ALL=C sort ray125.out > fast.sorted
  cmp scalar.sorted fast.sorted
fi
{
 python3 compare.py high.out high2.out
 cat screen.txt match.txt orbit.txt direct.txt
 echo "direct degree-two filter agrees on all sections"
 python3 verify.py orbits.out ray170.out ray125.out
} > results.txt
diff -u "$here/results.txt" results.txt
cat results.txt
