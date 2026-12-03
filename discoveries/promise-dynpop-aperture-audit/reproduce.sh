#!/bin/sh
set -eu
cd "$(dirname "$0")"
download() {
    file="$1"; url="$2"
    if [ ! -s "$file" ]; then
        curl --fail --location --silent --show-error "$url" -o "$file.tmp"
        mv "$file.tmp" "$file"
    fi
}
download 3.txt 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41550-026-03017-y/MediaObjects/41550_2026_3017_MOESM3_ESM.txt'
zenodo='https://zenodo.org/api/records/17512860/files'
for f in SDSSDR17_MaNGA_JAM.fits SDSSDR17_MaNGA_MGE.zip SDSSDR17_MaNGA_gNFW_cyl_Vcirc_ApJS.txt; do
    download "$f" "$zenodo/$f/content"
done
sha256sum -c inputs.sha256
python3 matched.py
python3 robust.py
python3 numeric.py
