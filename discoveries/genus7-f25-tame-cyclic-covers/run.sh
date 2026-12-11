#!/usr/bin/env bash
set -Eeuo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
for k in 2 3; do
 for n in 4 8; do
  g++ -O3 -std=c++20 -DNS="$k" "cyclic$n-search.cpp" -o "$tmp/c$n-$k"
  if [[ "$n" == 4 ]]; then
   if [[ "$k" == 2 ]]; then "$tmp/c$n-$k" 80 >"$tmp/o$n-$k"; else "$tmp/c$n-$k" 80 literal >"$tmp/o$n-$k"; fi
  else "$tmp/c$n-$k" >"$tmp/o$n-$k"; fi
 done
done
for n in 4 8; do cmp "$tmp/o$n-2" "$tmp/o$n-3"; done
{
 python3 tame-cyclic-genus7.py
 python3 tame-cyclic-independent.py
 cat "$tmp/o4-2"
 grep -v '^H ' "$tmp/o8-2"
 python3 cyclic8-witness.py
 python3 cyclic16-descent.py
 python3 wild-mod5.py
} >"$tmp/out"
cat "$tmp/out"
diff -u expected.txt "$tmp/out"
