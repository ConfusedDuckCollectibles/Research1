#!/bin/bash
set -Eeuo pipefail
root=https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public
for pair in 2009:F 2011:G 2013:H 2015:I 2017:J 2021:L; do
  y=${pair%:*}; c=${pair#*:}
  for name in DEMO BMX GHB DIQ SMQ GLU; do
    f="${name}_${c}.xpt"
    [[ -s "$f" ]] || curl -fLSs --retry 2 "$root/$y/DataFiles/${name}_${c}.XPT" -o "$f.tmp"
    if [[ -f "$f.tmp" ]]; then mv "$f.tmp" "$f"; fi
  done
done
sha256sum -c input-sha256.txt
