#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
here="$(cd "$(dirname "$0")" && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"
base=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1
prior=5ae571f3c18eb30c7dcee188e79893505c70f661
cover=ca2bb7885893f0f63b1b142363193c55cc89a92a
for f in high61.cpp poly.hpp screen.py match.py compare.py direct.cpp orbit.py rayfast.cpp ray6.cpp; do
  curl -fsSL --retry 2 "$base/$prior/discoveries/genus7-f25-genus6-sign-61-branch-cap/$f" -o "$f"
done
curl -fsSL --retry 2 "$base/$cover/discoveries/genus7-f25-genus4-sign-cover-census/cover.cpp" -o cover.cpp
cp "$here"/{enumerate_fast.cpp,profile_orbit.cpp} .
for f in rayfast.cpp ray6.cpp; do
  sed 's/L==27||L==28/L==29/' "$f" > mod.cpp
  mv mod.cpp "$f"
  grep -q 'assert(L==29)' "$f"
done
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}"
cc() { "${CXX:-c++}" -O3 -fopenmp -std=c++20 "$@"; }
cc high61.cpp -DMAXBAD=4 -DMINBAD=4 -o high
cc high61.cpp -DMAXBAD=4 -DMINBAD=4 -DNS=3 -DREVERSE -DAUX=6 -o alternate
for k in enumerate_fast profile_orbit direct rayfast ray6; do cc "$k.cpp" -o "$k"; done
./high >high.out
./alternate >alternate.out
python3 compare.py high.out alternate.out >census.log
./enumerate_fast 25 >real.txt
python3 screen.py real.txt 3 >formal.out 2>formal.log
python3 match.py formal.out >/dev/null 2>early.log
./profile_orbit early.txt <high.out >profile.out
./direct --degree-two <high.out | sort >degree-two.sorted
cut -d ';' -f2- profile.out | sed 's/^ //' | sort >degree-two-packed.sorted
cmp degree-two.sorted degree-two-packed.sorted
python3 match.py formal.out profile.out >matched.txt 2>match.log
python3 orbit.py matched.txt >orbits.txt 2>orbit.log
./direct <orbits.txt >direct.log
./rayfast 4591 64 <orbits.txt | sort >ray-a.sorted
./rayfast 5713 64 <orbits.txt | sort >ray-b.sorted
./ray6 5713 64 <orbits.txt | sort >scalar.sorted
python3 "$here/verify.py" "$here"
