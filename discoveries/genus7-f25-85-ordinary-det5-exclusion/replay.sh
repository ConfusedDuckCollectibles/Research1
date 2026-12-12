#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
mkdir -p ord surface d8 genus7-f25-87-exclusion genus7-f25-88-exclusion det6
base=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/d4b14df26a418e2f7b64f5ad6b3e95ccbf06f759/discoveries
get(){ curl -fsSL --retry 2 --max-time 45 "$1" -o "$2"; }
pids=()
get https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19/dim5 dim5 & pids+=("$!")
for f in genus7-f25-87-exclusion/verify.cpp genus7-f25-88-exclusion/quatern.cpp; do get "$base/$f" "$f" & pids+=("$!"); done
get "$base/genus7-f25-86-four-types/ordprep.py" ordprep.py & pids+=("$!")
get "$base/genus7-f25-86-exclusion/d8.py" d8/d8.py & pids+=("$!")
for f in seven.py sevenlib.py; do get "$base/genus7-f25-86-determinant-seven-exclusion/$f" "surface/$f" & pids+=("$!"); done
if [[ ${REPLAY_DET6:-1} = 1 ]]; then
 for f in replay.sh lattice.cpp expected-lattices.txt; do get "$base/genus7-f25-85-ordinary-det4-exclusion/$f" "det6/$f" & pids+=("$!"); done
fi
for pid in "${pids[@]}"; do wait "$pid"; done
sha256sum -c <<<"b6946e99d8ecdca4e6b8dd1f860a53c184e7384682494264fd667af9fca1ffc4  dim5"
cp surface/sevenlib.py d8/
cp "$src"/ord/*.cpp ord/
cp "$src"/surface/*.cpp surface/
cp "$src"/d8/*.cpp d8/
opt=()
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then opt+=(-mavx2); fi
pids=()
for b in ord/large ord/markcoord surface/seven d8/quick d8/packed; do
 "${CXX:-g++}" -O3 -std=c++20 "${opt[@]}" "$b.cpp" -o "$b" & pids+=("$!")
done
python3 ordprep.py 5 dim5 > input5
for pid in "${pids[@]}"; do wait "$pid"; done
ord/large 5 10 5 < input5 > forward
ord/large 5 10 5 reverse < input5 > reverse
python3 "$src/check.py"
ord/markcoord 5 10 5 < input5 > coords
python3 "$src/auto4.py" > witness
grep -Fqx 'u ((3, 0), (0, -1), (0, -2), (2, -1), (-3, 0))' witness
grep -Fqx 'fix 10' witness
grep -Fqx 'order five witness exact' witness
if [[ ${REPLAY_DET6:-1} = 1 ]]; then bash det6/replay.sh > det6/run.log & d6=$!; fi
(
 cd surface
 python3 seven.py
 for i in 0 1 2 3; do
  for k in 0 1 2 3; do
   srcfile=seven-$i-$k.bin
   ./seven "$srcfile" "$i" > "$srcfile.a" 2> "$srcfile.1" &
   a=$!
   ./seven "$srcfile" "$i" alt > "$srcfile.b" 2> "$srcfile.2" &
   b=$!
   wait "$a"; wait "$b"
   test ! -s "$srcfile.a"; test ! -s "$srcfile.b"
   cmp "$srcfile.1" "$srcfile.2"
   grep -Eq '^tested 2848300 .* residual 0 rank4 175$' "$srcfile.1"
   cat "$srcfile.1"
  done
 done
) > seven.log & seven=$!
(
 cd d8
 python3 d8.py 1 2
 for i in 1 2; do
  ./quick "deight$i.bin" 1 3 > "$i.q" 2> "$i.qlog" & q=$!
  ./packed "deight$i.bin" 1 3 354025 alternate > "$i.p" 2> "$i.plog" & p=$!
  wait "$q"; wait "$p"
  test ! -s "$i.q"; test ! -s "$i.p"
  expected=48290
  [[ $i = 1 ]] || expected=40058
  grep -Fq "extension count tested $expected retained 0 counts 470:$expected" "$i.qlog"
  grep -Fq "extension count tested $expected retained 0 counts 470:$expected" "$i.plog"
  cat "$i.qlog" "$i.plog"
 done
) > eight.log & eight=$!
wait "$seven"; wait "$eight"
if [[ ${REPLAY_DET6:-1} = 1 ]]; then wait "$d6"; grep -F '96 sections' det6/run.log; fi
cat seven.log eight.log
echo 'Ordinary determinant-five candidate excluded; the quartic elliptic type remains.'
