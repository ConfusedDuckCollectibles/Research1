#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
# AVX2 is optional: the reference enumerator has a portable scalar fallback.
flags=(-std=c++20 -O3 -fopenmp)
if [[ "${AVX2:-0}" = 1 ]]; then flags+=(-mavx2); fi
for prog in direct58-paired ray58 ray58-brute ray58-original-simd ray58-mask ray58-double profile58 profile58-all-points canonical58 precanonical58; do
  "${CXX:-g++}" "${flags[@]}" "$prog.cpp" -o "$prog"
done
