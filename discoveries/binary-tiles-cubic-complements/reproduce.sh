#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 gold.py
orb="$(python3 gold_orbits.py)"
test "$(printf '%s\n' "$orb" | wc -l)" -eq 11
printf '%s\n' "$orb"
python3 independent_common.py
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -std=c++20 common_clique.cpp -o "$tmp/clique"
cat E.txt T.txt | "$tmp/clique" 0 > "$tmp/zero"
cat E.txt T.txt | "$tmp/clique" 1 > "$tmp/one"
grep '^END 16 ' "$tmp/zero"
grep '^END 16 ' "$tmp/one"
