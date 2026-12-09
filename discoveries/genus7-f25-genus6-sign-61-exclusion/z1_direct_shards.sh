#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${DIRECT_THREADS:-2}"
mkdir -p z1-direct-shards
while :; do
 shopt -s nullglob
 for f in z1-profile-shards/*.orbits; do
  n="${f##*/}";n="${n%.orbits}"
  [[ -s "z1-profile-shards/$n.json" ]] || continue
  [[ -s "z1-direct-shards/$n.log" ]] && continue
  ./p1/direct <"$f" >"z1-direct-shards/$n.part"
  want="$(wc -l <"$f")"
  grep -qx "direct Horner recheck $want representatives" "z1-direct-shards/$n.part"
  mv "z1-direct-shards/$n.part" "z1-direct-shards/$n.log"
  printf '%s: %s exact profiles verified\n' "$n" "$want"
 done
 [[ "$(find z1-direct-shards -name '[0-9]*-[0-9]*.log' | wc -l)" -eq 88 ]] && break
 sleep 4
done
