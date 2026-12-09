#!/bin/sh
set -eu
cd "$(dirname "$0")"
here="$(pwd)"
old=../genus7-f25-88-exclusion
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT HUP INT TERM
cp "$old/principal.txt" "$build/"
cxx=${CXX:-g++}
"$cxx" -O3 -std=c++20 -fopenmp rank2.cpp -o "$build/rank2"
"$cxx" -O3 -std=c++20 -fopenmp search.cpp -o "$build/search"
python3 -B witness.py
(cd "$build"; ./rank2; python3 -B "$here/systems.py"; ./search > standard.out)
cmp standard.out "$build/standard.out"
(cd "$build"; python3 -B "$here/systems.py" --alternate; ./search > alternate.out)
cmp alternate.out "$build/alternate.out"
if [ "${1:-}" = --all ]; then
  (cd "$build"; python3 -B "$here/systems.py" --all; ./search > all.out)
  tail -n 1 "$build/all.out"
fi
echo "Verified the 84-point witness and both 85–92 exclusions."
