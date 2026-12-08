#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
w=$(mktemp -d); trap 'rm -rf "$w"' EXIT
for p in search independent; do
  g++ -std=c++20 -O3 "$p.cpp" -o "$w/$p"
  "$w/$p" > "$w/$p.txt"
  diff -u reference-line.txt "$w/$p.txt"
done
for p in elliptic cyclic; do
  ALT_FIELD=0 python3 "$p.py" > "$w/$p.a"
  ALT_FIELD=1 python3 "$p.py" > "$w/$p.b"
  diff -u "reference-$p.txt" "$w/$p.a"
  diff -u "$w/$p.a" "$w/$p.b"
done
echo 'All exact checks agree.'
