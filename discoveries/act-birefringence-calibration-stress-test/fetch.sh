#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
src='https://lambda.gsfc.nasa.gov/data/act/pspipe'
p='source/dr6_data'
mkdir -p "$p"/{binning,best_fits,sacc_files}
get(){ if [[ ! -f "$2" ]]; then curl --retry 2 -fLsS "$1" -o "$2.partial"; mv "$2.partial" "$2"; fi; }
get https://arxiv.org/pdf/2611.37678v1 mass.pdf
get https://raw.githubusercontent.com/pdp79/act_dr6_analysis/fccbe165e60a37ff436275180f7f046985515d42/binning.py source/binning.py
get "$src/binning/binning_50" "$p/binning/binning_50"
if [[ ! -f "$p/best_fits/dr6_lcdm_best_fits/cmb.dat" ]]; then
  get "$src/best_fits/act_dr6.02_best_fits_dr6_lcdm.tar.gz" cmb.tar.gz
  tar xzf cmb.tar.gz -C "$p/best_fits" dr6_lcdm_best_fits/cmb.dat
fi
if [[ ! -f "$p/sacc_files/v1.0/dr6_data.fits" ]]; then
  get "$src/sacc_files/dr6_data.tar.gz" full.tar.gz
  printf '5f5a68b76e0bb074bb0333e7c1b5ba9b556ccd29e58eb66f4cb4251805825383  full.tar.gz\n' | sha256sum -c -
  tar xzf full.tar.gz -C "$p/sacc_files" v1.0/dr6_data.fits
fi
sha256sum -c input-sha256.txt
