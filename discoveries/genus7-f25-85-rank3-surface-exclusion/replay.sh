#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
cd "$t"
cp "$here"/*.py "$here"/*.cpp .
base=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/b4a0bb50e5cc8ecfa0b895a84e3418e0d476cf99/discoveries/genus7-f25-88-exclusion
for f in quatern.cpp principal.txt init.py verify.cpp; do curl -fsS --retry 1 "$base/$f" -o "$f"; done
sed 's/int main(){/int oldverify(){/' verify.cpp > helper.cpp
python3 init.py
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
for f in lattice screen reverse det7; do "${CXX:-g++}" -O3 -mavx2 -mpopcnt -fopenmp -std=c++20 "$f.cpp" -o "$f"; done
./lattice 3 5 > cross.out
python3 fastorb.py
python3 auto.py > reps.txt
for f in 0 1 2 3; do python3 sections.py "$f" & done
wait
./screen "$OMP_NUM_THREADS" > screen.out
./reverse "$OMP_NUM_THREADS" > reverse.out
sort screen.out > a; sort reverse.out > b; cmp a b
test "$(awk '$1=="finish"{n+=$8;m+=$9;r+=$11} END{print NR,n,m,r}' a)" = '70 78624 41436 0'
python3 det7gen.py '-1,-2,-2,3'
./det7 0 0 > a
./det7 0 1 > b
test "$(cat a)" = 'finish 0 0 21093696 8688 1764 0'
test "$(cat b)" = 'finish 0 1 21093696 8688 1764 0'
echo 'Both rank-three determinant-six types are excluded.'
