#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p inputs data
fetch() { curl --retry 2 -fLsS "$1" -o "$2"; }
fetch https://arxiv.org/pdf/2611.16005v1 inputs/bansal.pdf
fetch https://github.com/CobayaSampler/planck_native_data/releases/download/v1/planck_2018_lowE.zip inputs/lowE.zip
fetch https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/planck_2020_lollipop.tar.gz inputs/pr4.tar.gz
sha256sum -c <<'SUMS'
98c7843f00b6852d301b144fae342653750e354dace0621fe281ac8e7a3a1ce6  inputs/bansal.pdf
7537a97805952b862198b4319bf2dbc286200b945631f96583f254fd42a4183c  inputs/lowE.zip
115564f7acc239f1d47ecac264c93baa702f15f814497211bd24f7ebf9f19a3c  inputs/pr4.tar.gz
SUMS
unzip -p inputs/lowE.zip prob_table.txt > prob_table.txt
tar xzf inputs/pr4.tar.gz -C data
python check_vector.py inputs/bansal.pdf
python figure.py inputs/bansal.pdf > spectra.jsonl
python pr4.py spectra.jsonl > scores.jsonl
python report.py scores.jsonl
