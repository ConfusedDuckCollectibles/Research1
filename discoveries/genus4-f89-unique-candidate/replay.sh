#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python weil89.py
python classify.py
python exception.py
python rank2.py
python search2.py
g++ -O3 -std=c++20 independent.cpp -o independent
./independent
g++ -O3 -msse4.1 -std=c++20 cover.cpp -o cover
g++ -O3 -std=c++20 split89.cpp -o split89
python elliptic.py
jobs=()
for f in base-*.txt; do
  ./cover "$f" > "$f.log" & jobs+=("$!")
done
for pid in "${jobs[@]}"; do wait "$pid"; done
cat base-*.txt.log
test "$(grep -l "through pivot 5 tested 5647514669 hits 0" base-*.txt.log | wc -l)" -eq 6
python cover_genus2.py
python cover_genus2.py --reverse
./split89
