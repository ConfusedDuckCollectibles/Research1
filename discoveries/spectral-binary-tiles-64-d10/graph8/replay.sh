#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for x in cubic-three cubic-three-replay cubic-four cubic-four-replay allcovers prove4 masks-native; do
  g++ -std=c++20 -O3 "$x.cpp" -o "$x"
done
./cubic-three > cubic-three-bad.txt 2> cubic-three.log
./cubic-three-replay > cubic-three-replay-bad.txt 2> cubic-three-replay.log
test ! -s cubic-three-bad.txt
test ! -s cubic-three-replay-bad.txt
for f in cubic-three{,-replay}.log; do
  test "$(awk '$2=="seen"{print $3}' "$f" | xargs)" = "1 1023 174251 6347715"
done
./cubic-four > cubic-four-bad.txt 2> cubic-four.log
./cubic-four-replay > cubic-four-replay-bad.txt 2> cubic-four-replay.log
for f in cubic-four{,-replay}.log; do
  grep -qx "4 seen 53743987 positive 53742307 negative 1680" "$f"
done
python3 affine-four.py > affine-four-full.out
python3 compare-four.py
./allcovers > allcovers.txt 2>allcovers.log
grep -F "covers through zero 12096 unique Walsh zero masks 1788" allcovers.log
test "$(wc -l < allcovers.txt)" -eq 1788
./masks-native
python3 quotient_pairs.py
./prove4 > cert-4.out
python3 check4.py
