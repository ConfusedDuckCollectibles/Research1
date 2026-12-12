#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp -- "$src"/*.py "$src"/*.cpp "$d"/
cd "$d"
base=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/814ac5dfd75e33227e2d3bf14db4bd50bd95ed8a/discoveries/genus7-f25-86-determinant-seven-exclusion
curl -LfSs --retry 1 --max-time 40 "$base/sevenlib.py" -o sevenlib.py
printf '%s  %s\n' 5b811f53d081f80f3afdf2f23675c9f1c9d3b4ed5a5254fbcf191decada0c437 sevenlib.py | sha256sum -c
opts=()
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then opts+=(-mavx2); fi
"${CXX:-g++}" "${opts[@]}" -O3 -std=c++20 quick.cpp -o quick
"${CXX:-g++}" "${opts[@]}" -O3 -std=c++20 packed.cpp -o packed
if [[ ${FULL_SCALAR:-0} == 1 ]]; then "${CXX:-g++}" -O3 -std=c++20 d8.cpp -o scalar; fi
workers=()
for i in 0 1 2 3 4; do (
  python3 d8.py "$i"
  ./quick "deight$i.bin" "$i" 3 > "fwd$i.hits" 2>"fwd$i.log"
  ./packed "deight$i.bin" "$i" 3 354025 alternate > "quick$i.hits" 2>"quick$i.log"
  if [[ ${FULL_SCALAR:-0} == 1 ]]; then
    for j in 0 1 2; do ./scalar "deight$i.bin" "$i" "$j" >"hits$i-$j" 2>"run$i-$j"; done
  fi
) & workers+=("$!"); done
for p in "${workers[@]}"; do wait "$p"; done
python3 verify.py
