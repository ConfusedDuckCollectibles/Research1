#!/usr/bin/env bash
set -Eeuo pipefail
cd "$(dirname "$0")"
d="$(mktemp -d)"
trap 'rm -rf "$d"' EXIT
for k in 2 3; do
 for q in v4-genus7-search rank3-all-rational rank3-nonrational; do
  g++ -O3 -std=c++20 -DNS="$k" "$q.cpp" -o "$d/$q-$k"
  "$d/$q-$k" > "$d/$q-$k.out"
 done
done
for q in v4-genus7-search rank3-all-rational rank3-nonrational; do cmp "$d/$q-2.out" "$d/$q-3.out"; done
for q in v4-223-lifts v4-133-tight v4-133-lagrange; do
 g++ -O3 -std=c++20 "$q.cpp" -o "$d/$q"
 "$d/$q" > "$d/$q.out"
done
cmp <(grep '^R ' "$d/v4-133-tight.out"|sort) <(grep '^R ' "$d/v4-133-lagrange.out"|sort)
cp rank3-nonrational.cpp rank3-trace-replace.py "$d/"
(cd "$d"; python3 rank3-trace-replace.py; g++ -O3 -std=c++20 -DNS=3 rank3-trace.cpp -o rank3-trace; ./rank3-trace >rank3-trace.out)
cmp <(grep '^HIST' "$d/rank3-all-rational-2.out"|sed 's/^HIST /H 7 /') <(grep '^H 7 ' "$d/rank3-trace.out")
cmp <(grep '^H ' "$d/rank3-nonrational-2.out") <(grep '^H ' "$d/rank3-trace.out"|grep -v '^H 7 ')
export LC_ALL=C
{
 grep -E '^(ALPHA|TOTAL)' "$d/v4-genus7-search-2.out"
 cat "$d/v4-223-lifts.out"
 grep '^VERIFY' "$d/v4-133-lagrange.out"
 grep '^PATTERN' "$d/rank3-trace.out"
 python3 controls.py
} >"$d/results"
cat "$d/results"
diff -u expected.txt "$d/results"
