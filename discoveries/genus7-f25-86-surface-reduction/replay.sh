#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
ln -s "$(pwd)/../genus7-f25-88-exclusion/principal.txt" "$build/principal.txt"
ln -s "$(pwd)/../genus7-f25-86-cubic-cover/ramified-min.out" "$build/ramified-min.out"
g++ -O3 -std=c++20 surface.cpp -o "$build/surface"
(cd "$build"; ./surface) | diff - surface.out
python3 verify.py | diff - verify.out
