#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
source_dir=$PWD
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cp -- "$source_dir"/*.py "$source_dir"/inputs.sha256 "$work"/
cd "$work"
mkdir lens
fetch() { curl -fLsS --retry 2 --max-time 90 "$1" -o "$2"; }
export OPENBLAS_NUM_THREADS=1
base=https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR
td=https://raw.githubusercontent.com/TDCOSMO/TDCOSMO2025_public/d7f38db341f68be1df0d9ac1fc528c45113f94cf/TDCOSMO_sample
lvk=https://zenodo.org/api/records/20378418/files
pids=()
fetch https://arxiv.org/pdf/2612.15168v1 qi.pdf & pids+=($!)
fetch "$base/Pantheon%2BSH0ES.dat" pp.dat & pids+=($!)
fetch "$base/Pantheon%2BSH0ES_STAT%2BSYS.cov" pp.cov & pids+=($!)
for f in GW170817_H0_posterior.json icarogw_mltp_spectral.json;do fetch "$lvk/$f/content" "$f" & pids+=($!);done
while read -r line f; do
 if [[ $f == lens/* ]];then fetch "$td/${f#lens/}" "$f" & pids+=($!);fi
done < inputs.sha256
for p in "${pids[@]}";do wait "$p";done
sha256sum -c inputs.sha256
python3 extract_figure.py
python3 lens_floor.py pp & a=$!
python3 lens_floor.py flat3065 & b=$!
python3 lens_floor.py refined & c=$!
python3 lens_marginal.py 7 & d=$!
for j in "$a" "$b" "$c" "$d";do wait "$j";done
python3 forecast.py
python3 sensitivity.py
