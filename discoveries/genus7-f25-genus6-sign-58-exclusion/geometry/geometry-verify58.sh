#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
z="$1"
for f in "z$z-f1" "z$z-f2"; do
 python3 merge58.py "$f" >"$f.coverage"
 grep -q '5601/5601' "$f.coverage"
 options=()
 [[ "$f" != "z$z-f2" ]] || options+=(--alternate)
 cat "$f/"*.out | ./canonical58 "${options[@]}" >"$f.keys.part" 2>"$f.report.part"
 mv "$f.keys.part" "$f.keys"; mv "$f.report.part" "$f.report"
done
cmp "z$z-f1.keys" "z$z-f2.keys"
cmp "z$z-f1.report" "z$z-f2.report"
cat "z$z-f1.report"
sha256sum "z$z-f1.keys" "z$z-f2.keys"
