#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
pin=ca2bb7885893f0f63b1b142363193c55cc89a92a
curl -fLsS --retry 2 "https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/$pin/discoveries/genus7-f25-genus4-sign-cover-census/cover.cpp" -o cover.cpp
cp "$here"/{high61.cpp,poly.hpp,enumerate.cpp,profile.cpp,screen.py,prefixes.py,match.py,direct.cpp,orbit.py,rayfast.cpp,ray6.cpp,compare.py,check.py} .
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}"
cc() { "${CXX:-c++}" -O3 -fopenmp -std=c++20 "$@"; }
for f in enumerate profile direct rayfast ray6; do cc "$f.cpp" -o "$f"; done
for z in 7 5; do
 bad=$(((11-z)/2))
 cc high61.cpp -DMAXBAD="$bad" -DMINBAD="$bad" -o high
 cc high61.cpp -DMAXBAD="$bad" -DMINBAD="$bad" -DNS=3 -DREVERSE -DAUX=6 -o high2
 ./high > high.out
 ./high2 > high2.out
 ./profile < high.out > profile.out
 python3 prefixes.py profile.out > seed.txt
 ./enumerate 25 seed < seed.txt > real.txt
 python3 screen.py real.txt "$z" > formal.out 2>formal.txt
 python3 match.py formal.out profile.out > matched.txt 2>match.txt
 python3 orbit.py matched.txt > orbits.txt 2>orbit.txt
 ./direct < orbits.txt >direct.txt
 if [ "$z" = 7 ]; then a=190;b=150;else a=170;b=125;fi
 ./rayfast 4591 "$a" < orbits.txt >ray-a.txt
 ./rayfast 5713 "$b" < orbits.txt >ray-b.txt
 if [ "${FULL_SCALAR:-1}" = 1 ]; then
  ./ray6 5713 "$b" < orbits.txt >scalar.txt
  LC_ALL=C sort scalar.txt > scalar.sorted
  LC_ALL=C sort ray-b.txt > fast.sorted
  cmp scalar.sorted fast.sorted
 fi
 {
  echo "Rational simple branch places: $z"
  python3 compare.py high.out high2.out
  cat formal.txt match.txt orbit.txt direct.txt
  python3 check.py "$z" orbits.txt ray-a.txt ray-b.txt
 } >> results.txt
done
diff -u "$here/results.txt" results.txt
cat results.txt
