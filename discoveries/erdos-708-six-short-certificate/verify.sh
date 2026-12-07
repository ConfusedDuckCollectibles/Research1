#!/bin/sh
set -eu
cd -- "$(dirname -- "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
c++ -std=c++17 -O2 finite.cpp -o "$tmp/finite"
"$tmp/finite" > "$tmp/remainder"
test ! -s "$tmp/remainder"
python3 thresholds.py
python3 replay.py
