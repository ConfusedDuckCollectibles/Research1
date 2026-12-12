#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
python3 replay.py > "$tmp"
diff -u results.json "$tmp"
echo 'Both likelihood implementations and all 676 completion pairs verified.'
