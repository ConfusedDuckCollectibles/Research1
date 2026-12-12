#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
cd "$tmp"
export PYTHONPATH="$here"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
python3 "$here/ungen.py" > alltasks
"${CXX:-g++}" -O3 -std=c++17 -mavx2 -mpopcnt -fopenmp "$here/screen.cpp" -o scan
./scan > unmarked.out
python3 "$here/altungen.py" > alltasks
"${CXX:-g++}" -O3 -std=c++17 -fopenmp "$here/scalar.cpp" -o independent
./independent > alternative.out
python3 "$here/check.py"
