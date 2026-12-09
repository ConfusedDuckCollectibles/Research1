#!/bin/sh
set -eu
cd "$(dirname "$0")"
old=../genus7-f25-88-exclusion
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT HUP INT TERM
cxx=${CXX:-g++}
python3 fast.py 9 > "$build/polynomials.out"
python3 sieve87.py "$build/polynomials.out" > "$build/sieve.out"
cmp "$build/sieve.out" sieve.out
if [ "${1:-}" = --full ]; then
    python3 defect8.py 9 > "$build/independent.out"
    cmp "$build/polynomials.out" "$build/independent.out"
fi
(cd "$old"; python3 validate.py | cmp - validate.out)
cp "$old/principal.txt" "$old/morita2.txt" "$old/morita3.txt" "$build/"
"$cxx" -std=c++20 -O3 -fopenmp verify.cpp -o "$build/prior"
"$cxx" -std=c++20 -O3 -fopenmp morequat.cpp -o "$build/census"
python3 mod4.py 0 | tail -n 1 > "$build/morita4.txt"
(cd "$build"; ./prior > prior.out; ./census > census.out)
cmp "$build/prior.out" "$old/verify.out"
cmp "$build/census.out" morequat.out
python3 mod4.py 1 | tail -n 1 > "$build/morita4.txt"
(cd "$build"; ./census > alt.out)
cmp "$build/alt.out" morequat.out
echo "87-point exclusion: exact checks agree"
