#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cxx="${CXX:-c++}"
"$cxx" -std=c++20 -O3 -Wall all.cpp -o "$work/a"
"$cxx" -std=c++20 -O3 -Wall -DNS=3 all.cpp -o "$work/b"
"$work/a" > "$work/a.txt" &
a=$!
"$work/b" > "$work/b.txt" &
b=$!
wait "$a"
wait "$b"
python3 compare.py "$work/a.txt" "$work/b.txt"
python3 witness.py
