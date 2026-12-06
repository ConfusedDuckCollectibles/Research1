#!/usr/bin/env bash
set -euo pipefail
mkdir -p nsidc
curl -fsSL 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41558-026-02758-y/MediaObjects/41558_2026_2758_MOESM1_ESM.pdf' -o supp.pdf
for p in 15 16; do pdfimages -f "$p" -l "$p" -j supp.pdf "p$p"; done
for m in {01..12}; do
 curl -fsSL "https://noaadata.apps.nsidc.org/NOAA/G02135/south/monthly/data/S_${m}_extent_v4.0.csv" -o "nsidc/$m.csv"
done
