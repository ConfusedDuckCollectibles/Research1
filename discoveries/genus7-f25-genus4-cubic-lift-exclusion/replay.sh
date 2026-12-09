#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
pin=ca2bb7885893f0f63b1b142363193c55cc89a92a
root="https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/$pin/discoveries/genus7-f25-genus4-sign-cover-census"
for f in sieve.py glues.py summarize.py cover.cpp n3.cpp smooth.hpp; do
  curl -fLsS --retry 2 "$root/$f" -o "$f"
done
cp "$here"/{high.cpp,low.cpp,summarize-lifts.py} .
python3 sieve.py A 3 > formal.out
python3 glues.py formal.out > glue.out
python3 summarize.py prepare
for f in cover n3 high low; do
  "${CXX:-g++}" -O3 -std=c++20 "$f.cpp" -o "$f"
done
pids=()
for i in 0 1 2; do
  (./cover "$i" | ./n3 "$i" > "sign$i.out") &
  pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
awk '$5<=53{print > ("lowin" NR%6)} $5>=56{print > ("highin" NR%6)}' sign?.out
pids=()
for i in {0..5}; do
  (./low < "lowin$i" > "lows$i"; ./high < "highin$i" > "highs$i") &
  pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
python3 summarize-lifts.py lows? highs? > results.txt
diff -u "$here/results.txt" results.txt
cat results.txt
if [[ "${1:-}" == "--double" ]]; then
  pids=()
  for i in {0..5}; do
    (
      ./low 25 5713 <"lowin$i" >"alow$i"
      ./high reverse <"highin$i" >"ahigh$i"
      cmp "lows$i" "alow$i"
      cmp "highs$i" "ahigh$i"
    ) &
    pids+=("$!")
  done
  for p in "${pids[@]}"; do wait "$p"; done
  echo "Alternative relation sets and basis orders agree." >&2
fi
