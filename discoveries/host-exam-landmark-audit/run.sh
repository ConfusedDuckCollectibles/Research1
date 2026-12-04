#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
[[ -s suppl.pdf ]] || curl -fLsS https://ars.els-cdn.com/content/image/1-s2.0-S0140673626004228-mmc1.pdf -o suppl.pdf
[[ -s deck.pdf ]] || curl -fLsS https://clinicaltrialresults.org/wp-content/uploads/2026/03/Kim-HS.pdf -o deck.pdf
sha256sum -c <<'SUM'
63f44aea4774a6a73e2715f5b282f25f6c9dc5aef37cc2f644302193fdee63e9  suppl.pdf
78652207d86e22a42d655f51f201d992870aeeae5f6408c524e8b94c06fcc5de  deck.pdf
SUM
pdftotext -layout suppl.pdf suppl.txt
pdftotext -layout deck.pdf deck.txt
grep -E '319 \(14·1%\).*260 \(15·5%\)' suppl.txt
grep -E 'Clopidogrel[[:space:]]+2710[[:space:]]+2625[[:space:]]+2552' deck.txt
pdftoppm -f 39 -l 39 -r 150 -png suppl.pdf sl
python graph_check.py
python replay.py
if command -v tesseract &>/dev/null; then
  pdftoppm -f 38 -l 39 -r 155 -png suppl.pdf ocr
  tesseract ocr-38.png stdout 2>/dev/null | grep -E '2710 +2625 +2652'
  tesseract ocr-39.png stdout 2>/dev/null | grep -E '360 \(15.5%\)'
fi
