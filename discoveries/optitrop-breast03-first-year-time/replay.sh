#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
base=https://mediacenteratypon.nejmgroup-production.org
curl -fsSL --retry 2 "$base/NEJMoa2611997.pdf" -o main.pdf
curl -fsSL --retry 2 "$base/NEJMoa2611997_appendix.pdf" -o supp.pdf
sha256sum -c <<'CHECKSUMS'
060684b0a2f407cd67c915475605019c9225c2b878e7b87ce7ff52b5e9e7b36d  main.pdf
5c7c202498cbbbd424203cf25ee0f2d2df7638f837b0f8594e04d9d9eac2c7fd  supp.pdf
CHECKSUMS
pdftocairo -f 8 -l 8 -svg main.pdf km.svg
pdfimages -f 11 -l 11 -png supp.pdf pcurv
python3 "$here/estimate.py"
