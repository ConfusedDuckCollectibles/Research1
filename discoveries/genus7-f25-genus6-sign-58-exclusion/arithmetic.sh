#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
exec 8>.arith58.lock
flock -n 8 || exit 4
if [[ ! -s real58.txt ]]; then
  "${CXX:-g++}" -std=c++20 -O3 enumerate58.cpp -o enum58
  ./enum58 28 >real58.part
  [[ $(wc -l < real58.part) -eq 7263857 ]]
  mv real58.part real58.txt
fi
if [[ ! -s arith-screen-done.log ]]; then
  python3 screen_all58.py real58.txt arithmetic >arith-screen.part
  grep -q '^7263857 polynomials;' arith-screen.part
  mv arith-screen.part arith-screen-done.log
fi
for z in 0 2 4 6; do python3 geometry/keys58.py "$z" "arithmetic/z$z.out" "geometry/z$z-arith"; done
sha256sum --check arithmetic.sha256
if [[ "${VERIFY_REFERENCE:-0}" = 1 ]]; then
  for z in 0 2 4 6; do
    python3 screen_reference_stream.py real58.txt "$z" | cmp - "arithmetic/z$z.out"
  done
fi
