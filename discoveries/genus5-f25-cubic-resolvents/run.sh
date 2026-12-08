#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
c++ -std=c++17 -O3 check.cpp -o "$tmp/log"
c++ -std=c++17 -O3 -DDIRECT check.cpp -o "$tmp/direct"
"$tmp/log" 2 > "$tmp/a"
"$tmp/direct" 2 > "$tmp/b"
cmp "$tmp/a" "$tmp/b"
"$tmp/direct" 3 > "$tmp/c"
cmp <(tail -2 "$tmp/a") <(tail -2 "$tmp/c")
cmp <(grep survivor "$tmp/a" | cut -d' ' -f8- | sort) <(grep survivor "$tmp/c" | cut -d' ' -f8- | sort)
cat "$tmp/a"
