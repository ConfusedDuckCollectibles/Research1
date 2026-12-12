#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
mkdir -p ord d8 genus7-f25-87-exclusion genus7-f25-88-exclusion
base=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/536e5e126b2153fef90a4b254b63f9d9a8bedfa2/discoveries
get(){ curl -fsSL --retry 2 --max-time 45 "$1" -o "$2"; }
pids=()
get https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19/dim7.gz dim7.gz & pids+=("$!")
for f in genus7-f25-87-exclusion/verify.cpp genus7-f25-88-exclusion/quatern.cpp; do get "$base/$f" "$f" & pids+=("$!"); done
get "$base/genus7-f25-86-ordinary-surface-exclusion/prepare.py" prepare.py & pids+=("$!")
get "$base/genus7-f25-86-exclusion/d8.py" d8/d8.py & pids+=("$!")
get "$base/genus7-f25-86-determinant-seven-exclusion/sevenlib.py" d8/sevenlib.py & pids+=("$!")
for f in quick.cpp packed.cpp; do get "$base/genus7-f25-85-ordinary-det5-exclusion/d8/$f" "d8/$f" & pids+=("$!"); done
for k in "${pids[@]}"; do wait "$k"; done
sha256sum -c <<<"b6a2b6f07b8fe8184e08783fa2032225b3cb6c56b63009496395a6729070e075  dim7.gz"
gzip -dc dim7.gz > dim7
python3 prepare.py 7 dim7 > input7
cp "$src"/{parallel,qcoord}.cpp ord/
opt=()
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then opt+=(-mavx2); fi
"${CXX:-g++}" -O3 -std=c++20 ord/parallel.cpp -o ord/parallel
"${CXX:-g++}" -O3 -std=c++20 ord/qcoord.cpp -o ord/qcoord
run_lattices(){
 local label=$1; shift
 local lo hi k=0
 local workers=()
 for lo in $(seq 1 654 5225); do
  hi=$((lo+653))
  LO=$lo HI=$hi ord/parallel 7 10 4 "$@" < input7 > "$label.$k" &
  workers+=("$!")
  k=$((k+1))
 done
 for k in "${workers[@]}"; do wait "$k"; done

}
run_lattices forward > forward.log & lf=$!
(
 cd d8
 python3 "$src/patch_surfaces.py"
 "${CXX:-g++}" -O3 -std=c++20 "${opt[@]}" packed.cpp -o packed
 "${CXX:-g++}" -O3 -std=c++20 "${opt[@]}" quick.cpp -o quick
 python3 d8.py 0 1 2 3 4 5 6
 expected=(38302 48290 40058 8757 8757 1783 1723)
 pids=()
 for i in 0 1 2 3 4 5 6; do
  (
   ./packed "deight$i.bin" "$i" 3 354025 alternate > "$i.phits" 2> "$i.plog"
   test ! -s "$i.phits"
   grep -Fq "extension count tested ${expected[$i]} retained 0 counts 468:${expected[$i]}" "$i.plog"
   # Types 1 and 2 have a stronger independent direct check at cutoff 470 in the prior replay.
   if [[ $i != 1 && $i != 2 ]]; then
    ./quick "deight$i.bin" "$i" 3 > "$i.qhits" 2> "$i.qlog"
    test ! -s "$i.qhits"
    grep -Fq "extension count tested ${expected[$i]} retained 0 counts 468:${expected[$i]}" "$i.qlog"
   fi
  ) & pids+=("$!")
 done
 for k in "${pids[@]}"; do wait "$k"; done
 cat *.plog *.qlog
) > surfaces.log & ss=$!
for i in 1 2 9 10 63 64 822 831 1017 1062 1222 1227 1462 1470 1474 1483 1484 1490 1500 1505 1685 1687 3664 3703 3864 3905 5075 5211; do
 CLASS=$i ord/qcoord 7 10 4 < input7 > "qc.$i"
 test "$(grep -c '^marked ' "qc.$i")" -ge 1
 python3 "$src/qauto.py" "$i"
done > witnesses.log
wait "$lf"; wait "$ss"
python3 "$src/check.py" witnesses.log forward.*[0-9] > forward.log
python3 "$src/branch_parity.py"
if [[ ${REVERSE_LATTICES:-0} = 1 ]]; then
 run_lattices reverse reverse
 python3 "$src/check.py" witnesses.log reverse.*[0-9] > reverse.log
 cmp forward.log reverse.log
fi
cat forward.log witnesses.log surfaces.log
echo 'The final 85-point type is excluded; the maximum is 84.'

