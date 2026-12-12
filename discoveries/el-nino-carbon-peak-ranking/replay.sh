#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [[ $# -eq 0 ]]; then
  curl -LfSs --retry 2 --max-time 150 'https://zenodo.org/api/records/21395747/files/Zenodo_submission_final.zip/content' -o "$tmp/archive.zip" &
  a=$!
  curl -LfSs --retry 2 --max-time 90 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41612-026-01613-3/MediaObjects/41612_2026_1613_MOESM1_ESM.docx' -o "$tmp/supp.docx" &
  b=$!
  wait "$a"; wait "$b"
  set -- "$tmp/archive.zip" "$tmp/supp.docx"
fi
python3 check.py "$1" "$2" > "$tmp/results.json"
diff -u results.json "$tmp/results.json"
echo 'Published lag table, reconstructed lags, and both numerical paths verified.'
