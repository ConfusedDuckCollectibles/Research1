#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
c++ -std=c++17 -O3 four.cpp -o "$out/four"
"$out/four" 2 > "$out/first.log"
"$out/four" 3 > "$out/second.log"
python3 orbit.py "$out/first.log" "$out/second.log"
for f in "$out/first.log" "$out/second.log"; do
  grep -E '^E |^divisor orbits|^total|^surviving histogram' "$f"
done
python3 hyper.py
