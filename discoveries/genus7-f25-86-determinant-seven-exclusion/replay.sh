#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp -- "$src"/*.py "$src"/*.cpp "$d"/
cd "$d"
up=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/d1bd2b683e615095f5e59a09a5ce7d35b4655588/discoveries
fetch() { curl -LfSs --retry 1 --max-time 40 "$1" -o "$2"; }
fetch https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19/dim7.gz dim7.gz &
a=$!
fetch "$up/genus7-f25-87-exclusion/verify.cpp" verify-original.cpp &
b=$!
fetch "$up/genus7-f25-88-exclusion/quatern.cpp" quatern-lib.cpp &
c=$!
wait "$a"; wait "$b"; wait "$c"
sed 's@../genus7-f25-88-exclusion/quatern.cpp@quatern-lib.cpp@' verify-original.cpp > verify-lib.cpp
sha256sum -c "$src/inputs.sha256"
gzip -dc dim7.gz >dim7.txt
python3 prepare.py 7 dim7.txt > input7.txt
CXX=${CXX:-g++}
"$CXX" -O3 -std=c++20 ord7-ext.cpp -o census
flag=()
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then flag+=(-mavx2); fi
"$CXX" -O3 -std=c++20 "${flag[@]}" seven.cpp -o seven
./census 7 9 <input7.txt >forward & p1=$!
./census 7 9 reverse <input7.txt >reverse & p2=$!
jobs=()
for a in 0 1 2 3; do (
    python3 seven.py "$a" audit
    for b in 0 1 2 3; do
        n="seven-$a-$b"
        ./seven "$n.bin" "$a" >"$n.hits" 2>"$n.log"
        ./seven "$n.bin" "$a" alternate >"$n-alt.hits" 2>"$n-alt.log"
        cmp "$n.log" "$n-alt.log"
        cmp <(sort "$n.hits") <(sort "$n-alt.hits")
        cat "$n.log"
    done
    python3 seven.py "$a" tangent | grep -E '^(hit|tangents) '
) >"run$a.log" 2>&1 & jobs+=("$!"); done
for pid in "${jobs[@]}"; do wait "$pid"; done
wait "$p1"; wait "$p2"
python3 binary.py
python3 verify-counts.py
