#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
pin=ca2bb7885893f0f63b1b142363193c55cc89a92a
curl -fLsS --retry 2 "https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/$pin/discoveries/genus7-f25-genus4-sign-cover-census/cover.cpp" -o cover.cpp
cp "$here"/{high.cpp,poly.hpp,profile-all.cpp,screen.py,match.py,enumerate.cpp,prefixes.py,direct.cpp,orbit.py,ray6.cpp,compare.py,ray-verify.py} .
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}"
cc() { "${CXX:-c++}" -O3 -fopenmp -std=c++20 "$@"; }
for f in profile-all direct ray6 enumerate; do cc "$f.cpp" -o "$f"; done
cc high.cpp -o high
cc high.cpp -DREVERSE -DNS=3 -DAUX=6 -o high2
cc high.cpp -DMAXBAD=2 -DMINBAD=2 -o mid
cc high.cpp -DMAXBAD=2 -DMINBAD=2 -DREVERSE -DNS=3 -DAUX=6 -o mid2
for f in high high2 mid mid2; do ./"$f" > "$f.out"; done
cat high.out mid.out | ./profile-all > both.prof
python3 prefixes.py both.prof > seeds.txt
./enumerate 22 seeds < seeds.txt > real.out 2> enumerate.txt
python3 screen.py real.out 4 > screened.out 2> screen.txt
python3 match.py screened.out both.prof > matched.out 2> match.txt
python3 orbit.py matched.out > orbits.out 2> orbit.txt
./direct < orbits.out > direct.txt
./ray6 4591 190 < orbits.out > ray.out
./ray6 5713 260 < orbits.out > alt.out
{
 echo "At least six rational branch places"
 python3 compare.py high.out high2.out
 echo "Exactly four rational branch places"
 python3 compare.py mid.out mid2.out
 cat screen.txt match.txt orbit.txt direct.txt
 python3 ray-verify.py orbits.out ray.out alt.out
} > results.txt
diff -u "$here/results.txt" results.txt
cat results.txt
