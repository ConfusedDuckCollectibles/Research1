#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
cp sieve.py glues.py summarize.py cover.cpp n3.cpp smooth.hpp "$tmp/"
cd "$tmp"
python3 sieve.py A 3 > formal.out
if [ "${1:-}" = "--double" ]; then
    python3 sieve.py A 3 sympy > independent.out
    cmp formal.out independent.out
fi
python3 glues.py formal.out > glue.out
python3 summarize.py prepare
"${CXX:-g++}" -O3 -std=c++20 cover.cpp -o cover
"${CXX:-g++}" -O3 -std=c++20 n3.cpp -o n3
for i in 0 1 2; do
  (./cover "$i" > "initial$i.out"; ./n3 "$i" <"initial$i.out" >"sign$i.out") &
  case "$i" in
   0) p0=$!;;
   1) p1=$!;;
   2) p2=$!;;
  esac
done
wait "$p0"
wait "$p1"
wait "$p2"
python3 summarize.py summarize
