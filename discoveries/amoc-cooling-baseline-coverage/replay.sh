#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
input=${1:-"$tmp/cmip.nc"}
if [[ $# -eq 0 ]]; then
  curl --fail --silent --show-error --location --retry 2 --max-time 180 \
    'https://media.githubusercontent.com/media/edualas/Temperatures_Europe_AMOC/67bd4a4baa5ba23cd7fa00ae9ed1e2e56767772c/data/package/cmip.nc' \
    -o "$input"
fi
"${PYTHON:-python3}" analyze.py "$input" > "$tmp/results.json"
diff -u results.json "$tmp/results.json"
echo 'AMOC paired-baseline coverage and both crossing checks reproduced.'
