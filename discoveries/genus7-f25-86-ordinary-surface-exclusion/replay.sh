#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp -- "$src"/*.py "$src"/*.cpp "$d"/
cd "$d"
f() { curl -fsSL --retry 1 --max-time 25 "$1" -o "$2"; }
p=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/d1bd2b683e615095f5e59a09a5ce7d35b4655588/discoveries
f https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19/dim7.gz dim7.gz
f "$p/genus7-f25-87-exclusion/verify.cpp" verify-original.cpp
f "$p/genus7-f25-88-exclusion/quatern.cpp" quatern-lib.cpp
sed 's@../genus7-f25-88-exclusion/quatern.cpp@quatern-lib.cpp@' verify-original.cpp > verify-lib.cpp
sha256sum -c "$src/inputs.sha256"
gzip -dc dim7.gz > dim7.txt
python3 prepare.py 7 dim7.txt > input7.txt
"${CXX:-g++}" -O3 -std=c++20 ord7-fast.cpp -o ord7-fast
opts=()
if grep -qw avx2 /proc/cpuinfo 2>/dev/null;then opts+=(-mavx2);fi
"${CXX:-g++}" -O3 -std=c++20 "${opts[@]}" ord-surface-scan.cpp -o surface
export LC_ALL=C
./ord7-fast 7 5 < input7.txt > forward &
a=$!
./ord7-fast 7 5 reverse < input7.txt > reverse &
b=$!
python3 ord-surface-eval.py
./surface | sort > primary.hits
./surface other | sort > secondary.hits
cmp primary.hits secondary.hits
printf '%s  %s\n' d400a172832f05669977af140291616e7ce4ac081adb696309833ef3ae39c272 primary.hits | sha256sum -c
python3 verify-directional.py
wait "$a"; wait "$b"
for f in forward reverse;do
 tail -1 "$f"
 grep -Fqx 'classes without norm3, complement short, excluded pair, surface pair, no pair, remaining classes 16 26973 11201 2420 2779 1885' "$f"
 awk '$1=="surface" {if ($3!=5 || $4!=5 || !(($5==1 && $6==-2)||($5==-1 && $6==2))) exit 1; n++} END{if (n!=2420)exit 1}' "$f"
done
