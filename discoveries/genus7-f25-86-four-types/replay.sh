#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ "${1:-}" ]; then dim5=$(realpath "$1"); fi
old=../genus7-f25-88-exclusion
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
if [ ! "${dim5:-}" ]; then
    dim5="$tmp/dim5"
    curl -fsSL https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19/dim5 -o "$dim5"
fi
printf '%s  %s\n' b6946e99d8ecdca4e6b8dd1f860a53c184e7384682494264fd667af9fca1ffc4 "$dim5" | sha256sum -c
python3 ordprep.py 5 "$dim5" > "$tmp/forms"
CXX=${CXX:-g++}
"$CXX" -std=c++20 -O3 ordrelease.cpp -o "$tmp/ordinary"
"$CXX" -std=c++20 -O3 ram3release.cpp -o "$tmp/ramified"
"$tmp/ordinary" 5 10 < "$tmp/forms" > "$tmp/ordinary.out"
"$tmp/ordinary" 5 10 reverse < "$tmp/forms" > "$tmp/reverse.out"
cmp "$tmp/ordinary.out" "$tmp/reverse.out"
cmp "$tmp/ordinary.out" ordinary.out
cp "$old/principal.txt" "$tmp/"
(cd "$tmp"; ./ramified > ramified.out)
cmp "$tmp/ramified.out" ramified.out
echo 'Two exact lattice checks agree with the published counts.'
