#!/usr/bin/env bash
# Fully replay and seal one phase branch once every shard is ready.
set -euo pipefail
cd "$(dirname "$0")"
z="$1"
[[ "$z" = 0 || "$z" = 2 ]]
exec 8>".phase-z$z-final.lock"
flock -n 8 || exit 4
p="phase-z$z-complete.log"
if [[ -s "$p" ]]; then cat "$p"; exit 0; fi
for ((lo=0;lo<5601;lo+=64)); do
  hi=$((lo+64)); if ((hi>5601)); then hi=5601; fi
  printf -v stem '%04d-%04d' "$lo" "$hi"
  if [[ ! -s "z$z-phase/$stem.json" ]]; then
    echo "Phase z=$z is incomplete at $stem" >&2; exit 3
  fi
done
test -s "geometry-z$z-complete.log"
tmp="phase-z$z-verified.part"
python3 verify58.py "$z" >"$tmp"
mv "$tmp" "$p"
cat "$p"
