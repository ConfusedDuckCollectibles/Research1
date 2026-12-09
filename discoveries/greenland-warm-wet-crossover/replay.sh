#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
verify() { printf '%s\n' 'ce556f9d4f00b7197bf7583771112d53  main_data.zip' | md5sum -c --quiet -; }
if ! [[ -s main_data.zip ]] || ! verify; then
  curl -fsSL --retry 2 'https://zenodo.org/api/records/21299754/files/main_data.zip/content' -o main_data.zip
  verify
fi
unzip -oq main_data.zip '*.nc' '*.xlsx'
python3 check.py
