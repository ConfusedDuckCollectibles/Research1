#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
cp "$here"/*.py "$here"/*.cpp "$tmp/"
cd "$tmp"
unset CYC_ALT
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
"${CXX:-g++}" -O3 -std=c++17 -fopenmp cyclic.cpp -o cyclic
"${CXX:-g++}" -O3 -std=c++17 -fopenmp deg5.cpp -o deg5
python3 cycgen.py > cyclic.in
./cyclic > cycmax.out
python3 verifymax.py
grep '^max' cycmax.out > normal.max
test "$(awk '{if($5>m)m=$5}END{print m}' normal.max)" = 76
python3 deg5gen.py > deg5.in
./deg5 > deg5.out
test "$(awk '{if($3>m)m=$3}END{print m}' deg5.out)" = 76
export CYC_ALT=1
python3 cycgen.py > cyclic.in
./cyclic scalar > alt.out
grep '^max' alt.out > alt.max
cmp normal.max alt.max
python3 deg5gen.py > deg5.in
./deg5 reverse > alt5.out
awk '{s+=$2;c+=$4;if($3>m)m=$3}END{print s,m,c}' deg5.out > deg5.sum
awk '{s+=$2;c+=$4;if($3>m)m=$3}END{print s,m,c}' alt5.out > alt5.sum
cmp deg5.sum alt5.sum
cat normal.max deg5.sum
