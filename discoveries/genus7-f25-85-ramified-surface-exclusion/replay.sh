#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cp "$here"/{check.cpp,orbn9.py,det744.cpp,det744gen.py,expected-lattice.txt,expected-surface.txt} .
base=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1
mkdir -p genus7-f25-88-exclusion genus7-f25-87-exclusion
p="$base/b4a0bb50e5cc8ecfa0b895a84e3418e0d476cf99/discoveries/genus7-f25-88-exclusion"
q="$base/cbe98147c59042ee33fe8db98a22fc1ae9808dff/discoveries/genus7-f25-87-exclusion"
s="$base/9180a97337d23e97a3c7d9c55e8937479c826a8d/discoveries/genus7-f25-85-rank3-surface-exclusion"
jobs=()
for f in quatern.cpp principal.txt init.py; do curl --retry 2 -fsS "$p/$f" -o "genus7-f25-88-exclusion/$f" & jobs+=($!); done
curl --retry 2 -fsS "$q/verify.cpp" -o genus7-f25-87-exclusion/verify.cpp & jobs+=($!)
for f in el.py base.py sections.py fastorb.py auto.py screen.cpp reverse.cpp; do curl --retry 2 -fsS "$s/$f" -o "$f" & jobs+=($!); done
for j in "${jobs[@]}"; do wait "$j"; done
cp genus7-f25-88-exclusion/{init.py,principal.txt} .
python3 orbn9.py > orbits.log
test "$(head -2 orbits.log)" = $'0 -3 -4 -2 3 18\n1 -3 -4 -2 4 18'
sed -i 's/m==447||m==449||m==459||m==461/m==437||m==439||m==441||m==443||m==445/' screen.cpp reverse.cpp
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
jobs=()
for f in check screen reverse det744; do "${CXX:-g++}" -O3 -mavx2 -mpopcnt -fopenmp -std=c++20 "$f.cpp" -o "$f" & jobs+=($!); done
python3 auto.py > all-reps.txt & jobs+=($!)
python3 sections.py 0 & jobs+=($!)
python3 sections.py 1 & jobs+=($!)
python3 det744gen.py -3,-4,-2,3 -3,-4,-2,4 & jobs+=($!)
for j in "${jobs[@]}"; do wait "$j"; done
awk '$1<2' all-reps.txt > reps.txt
test "$(wc -l < reps.txt)" = 30
./check 5 > first & c0=$!
./check 5 alt > second & c1=$!
./screen "$OMP_NUM_THREADS" > d6a
./reverse "$OMP_NUM_THREADS" > d6b
diff -u <(sort d6a) <(sort d6b)
test "$(awk '$1=="finish"{a++;b+=$8;c+=$9;d+=$11} END{print a,b,c,d}' d6a)" = '30 44604 7776 0'
for f in 0 1; do for d in 0 1; do ./det744 "$f" "$d"; done; done > d7
diff -u expected-surface.txt d7
wait "$c0"; wait "$c1"
diff -u expected-lattice.txt first
diff -u first second
echo 'Five ramified maximal-fourfold 85-point Weil types excluded.'
