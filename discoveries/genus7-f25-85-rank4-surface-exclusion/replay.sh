#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
cd "$temp"
cp "$here"/{rank4.cpp,orbits.py,expected-census.txt} .
root=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1
base="$root/b4a0bb50e5cc8ecfa0b895a84e3418e0d476cf99/discoveries/genus7-f25-88-exclusion"
surf="$root/9180a97337d23e97a3c7d9c55e8937479c826a8d/discoveries/genus7-f25-85-rank3-surface-exclusion"
jobs=()
for f in quatern.cpp principal.txt init.py verify.cpp; do curl -fsS --retry 2 "$base/$f" -o "$f" & jobs+=($!); done
for f in el.py base.py sections.py fastorb.py auto.py screen.cpp reverse.cpp; do curl -fsS --retry 2 "$surf/$f" -o "$f" & jobs+=($!); done
for j in "${jobs[@]}"; do wait "$j"; done
sed 's/int main(){/int oldverify(){/' verify.cpp > helper.cpp
sed -i '/^F=\[/a F.extend([((3,4),(-3,-2,-1,2)),((3,4),(-2,-3,-1,3))])' el.py
python3 init.py
python3 orbits.py
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
jobs=()
for f in rank4 screen reverse; do
  "${CXX:-g++}" -O3 -mavx2 -mpopcnt -fopenmp -std=c++20 "$f.cpp" -o "$f" & jobs+=($!)
done
python3 auto.py > all-reps.txt & jobs+=($!)
python3 sections.py 4 & jobs+=($!)
python3 sections.py 5 & jobs+=($!)
for j in "${jobs[@]}"; do wait "$j"; done
for a in 3 6; do ./rank4 "$a"; done > primary
diff -u expected-census.txt primary
sed -i 's/next(v for v in l if v!=one/next(v for v in reversed(l) if v!=one/g;s/next(mul(mul(e,v),one-e) for v in l/next(mul(mul(e,v),one-e) for v in reversed(l)/g' init.py
python3 init.py
for a in 3 6; do ./rank4 "$a"; done > alternative
diff -u primary alternative
awk '$1>=4' all-reps.txt > reps.txt
test "$(wc -l < reps.txt)" = 40
./screen "$OMP_NUM_THREADS" > forward & p=$!
./reverse "$OMP_NUM_THREADS" > backward & q=$!
wait "$p"; wait "$q"
sort forward > sx; sort backward > sy
diff -u sx sy
test "$(awk '$1=="finish"{n++;r+=$11} END{print n,r}' sx)" = '40 0'
test "$(awk '$1=="finish"{n+=$8;m+=$9} END{print n,m}' sx)" = '34452 33948'
echo 'Two rank-four 85-point Weil types are excluded.'
