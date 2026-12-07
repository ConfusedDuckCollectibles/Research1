#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
curl -fLsS 'https://zenodo.org/records/21299754/files/main_data.zip?download=1' -o main_data.zip
printf '%s\n' 'ce556f9d4f00b7197bf7583771112d53  main_data.zip' | md5sum -c
unzip -o main_data.zip 'main_data/1.nc' 'main_data/fig3_data_*' 'main_data/4_*'
