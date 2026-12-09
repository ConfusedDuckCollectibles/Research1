#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
while read -r n url check; do
  if ! ( [[ -f "$n.csv" ]] && printf '%s  %s\n' "${check#md5:}" "$n.csv" | md5sum -c --quiet - ); then
    curl -fsSL --retry 2 "$url" -o "$n.csv.part"
    printf '%s  %s\n' "${check#md5:}" "$n.csv.part" | md5sum -c --quiet -
    mv "$n.csv.part" "$n.csv"
  fi
done < urls.txt
python3 sensitivity.py
