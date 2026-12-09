#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
z="$1"
[[ "$z" = 0 || "$z" = 2 ]]
for i in 1 2; do
 f="z$z-f$i"
 python3 merge58.py "$f" >"$f.coverage.part"
 grep -q '5601/5601' "$f.coverage.part"
 mv "$f.coverage.part" "$f.coverage"
 opts=()
 if [[ "$i" = 2 ]]; then opts+=(--alternate); fi
 python3 merge58.py "$f" --emit | ./canonical58 "${opts[@]}" 2>"$f.report.part" | gzip -n -1 >"$f.keys.gz.part"
 gzip -t "$f.keys.gz.part"
 mv "$f.report.part" "$f.report"; mv "$f.keys.gz.part" "$f.keys.gz"
done
cmp "z$z-f1.report" "z$z-f2.report"
gzip -t "z$z-f1.keys.gz" "z$z-f2.keys.gz"
# With gzip -n, identical input streams produce identical bytes.
cmp "z$z-f1.keys.gz" "z$z-f2.keys.gz"
cat "z$z-f1.report"
for i in 1 2; do gzip -dc "z$z-f$i.keys.gz" | sha256sum; done
