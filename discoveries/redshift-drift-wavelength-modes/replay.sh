#!/usr/bin/env bash
set -euo pipefail
paper=${1:-}
if [[ -n $paper ]]; then paper=$(realpath "$paper"); fi
cd -- "$(dirname -- "$0")"
python3 check.py
python3 chunks.py
if [[ -n $paper ]]; then
  d=$(mktemp -d)
  trap 'rm -rf -- "$d"' EXIT
  pdfimages -f 11 -l 11 -png "$paper" "$d/fig"
  printf '%s  %s\n' 3279633db36438d73937161a5c922c416f01c865ffc283bca10ade54675365fa "$d/fig-002.png" | sha256sum --check --status
  python3 digitize.py "$d/fig-002.png" > "$d/fig8.csv"
  cmp fig8.csv "$d/fig8.csv"
  echo "Published-figure digitization reproduced exactly."
fi
