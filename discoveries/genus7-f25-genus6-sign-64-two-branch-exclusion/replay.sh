#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
url="https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/80dbc84e7d3399fcd82af78db3d432673c88a939/discoveries/genus7-f25-genus6-sign-64-branch-cap"
for f in high.cpp poly.hpp profile-all.cpp screen.py match.py enumerate.cpp prefixes.py direct.cpp orbit.py ray6.cpp compare.py; do
  curl -fLsS --retry 2 "$url/$f" -o "$f"
done
curl -fLsS --retry 2 "https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/ca2bb7885893f0f63b1b142363193c55cc89a92a/discoveries/genus7-f25-genus4-sign-cover-census/cover.cpp" -o cover.cpp
cp "$here"/{lowcheck.py,orbit-fast.py} .
mv orbit-fast.py orbit.py
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}"
cc() { "${CXX:-c++}" -O3 -fopenmp -std=c++20 "$@"; }
for f in profile-all direct ray6 enumerate; do cc "$f.cpp" -o "$f"; done
cc high.cpp -DMAXBAD=3 -DMINBAD=3 -o low
cc high.cpp -DMAXBAD=3 -DMINBAD=3 -DREVERSE -DNS=3 -DAUX=6 -o low2
./enumerate 22 > real.out 2> enumerate.txt &
a=$!
./low > low.out
./low2 > low2.out
wait "$a"
python3 screen.py real.out > formal.out 2> screen.txt
./profile-all < low.out > low.prof
python3 match.py formal.out low.prof > low.match 2> match.txt
python3 orbit.py low.match > low.orbits 2> orbit.txt
./direct < low.orbits > direct.txt
./ray6 4591 190 < low.orbits > ray.txt
./ray6 5713 150 < low.orbits > alt.txt
{
 python3 compare.py low.out low2.out
 cat screen.txt match.txt orbit.txt direct.txt
 python3 lowcheck.py low.orbits ray.txt alt.txt
} > results.txt
diff -u "$here/results.txt" results.txt
cat results.txt
