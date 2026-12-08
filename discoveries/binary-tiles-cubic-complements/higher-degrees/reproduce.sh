#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
c++ -O3 -std=c++20 close.cpp -o "$tmp/close"
c++ -O3 -std=c++20 alternate.cpp -o "$tmp/alternate"
selection="${1:-all}"
for spec in '3 11 240' '5 37 2048' '7 131 32768' '9 529 1346560' '11 2053 8388608' '13 8219 134217728' '15 32771 6630342656' '17 131081 34359738368' '19 524327 549755813888'; do
 set -- $spec "$selection"
 if [ "$4" != all ] && [ "$4" != "$1" ]; then continue; fi
 "$tmp/close" "$1" "$2" > "$tmp/main"
 "$tmp/alternate" "$1" "$2" > "$tmp/alt"
 cmp "$tmp/main" "$tmp/alt"
 tail -1 "$tmp/main"
 count="$(python3 validate.py "$1" "$2" "$tmp/main")"
 case "$count" in *"affine complements $3") printf '%s\n' "$count";; *) exit 1;; esac
 if [ "$1" = 9 ] && command -v node >/dev/null 2>&1; then node rref-check.js; fi
done
