#!/usr/bin/env bash
set -euo pipefail
SN=https://raw.githubusercontent.com/CobayaSampler/sn_data/61d96434cafc2770928322c38e5a750e686368ae
BAO=https://raw.githubusercontent.com/CobayaSampler/bao_data/bb0c1c9009dc76d1391300e169e8df38fd1096db
DES=https://raw.githubusercontent.com/des-science/DES-SN5YR/c9a4fcafc4cbd19bd750dee47fc76194a45c181f
src=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
work=${1:-"$src/data"}
mkdir -p "$work"
cd "$work"
get(){ if [[ ! -f "$2" ]]; then curl --retry 2 -fLSs "$1" -o "$2.tmp"; mv "$2.tmp" "$2"; fi; }
get "$SN/DES-Dovekie/DES-Dovekie_HD.csv" d.csv
get "$SN/DESY5/DES-SN5YR_HD.csv" o.csv
get "$SN/DES-Dovekie/covtot_inv_000.npz" dp.npz
get "$SN/DESY5/covsys_000.txt" ocov.txt
get "$DES/4_DISTANCES_COVMAT/DES-Dovekie_Metadata.csv" dm.csv
get "$BAO/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt" bao-cov.txt
get "$BAO/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt" bao-mean.txt
sha256sum -c "$src/input-sha256.txt"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$src/scan.py"
python "$src/independent.py"
python "$src/field.py"
python "$src/field-independent.py"
