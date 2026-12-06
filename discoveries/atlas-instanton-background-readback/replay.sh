#!/usr/bin/env bash
set -euo pipefail
root=https://atlas.web.cern.ch/Atlas/GROUPS/PHYSICS/PAPERS/STDM-2021-01
for f in fig_02 fig_04 figaux_02 figaux_05f figaux_06{a,b,c,d,e,f}; do
  if [ ! -e "$f.pdf" ]; then curl -fsSL "$root/$f.pdf" -o "$f.pdf"; fi
done
sha256sum -c figure-sha256.txt
python extract.py
python summarize.py
python independent.py
