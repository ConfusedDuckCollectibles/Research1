#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python witness-118.py
python weil.py > weil.out
test "$(wc -l < weil.out)" = 11
python reduced.py > reduced.out
test "$(grep -c '^  (1,' reduced.out)" = 9
python elliptic-types.py
for src in genus2-base genus2-dedup covers-odd-model covers-even-model triple-split triple-split-verify triple-stable triple-stable-bitplane; do
  g++ -O3 -mavx2 -std=c++17 "$src.cpp" -o "$src"
done
./genus2-base > genus2-base.out
./genus2-dedup < genus2-base.out > genus2-dedup.out
grep -qx 'distinct genus2 models 5' genus2-dedup.out
python genus2-replay.py
./covers-odd-model | tee double-odd.out
grep -q '28153210 tried, 32762 gates, 2 branch2' double-odd.out
test "$(grep -c '0 hit$' double-odd.out)" = 4
./covers-even-model | tee double-even.out
grep -q '28153210 tried 103807 gates 22 branch2 highest 118 targets 0' double-even.out
python audit120.py
for i in 1 2 3 4 5; do python verify-genus2-fast.py "$i"; done | tee double-independent.out
diff -u <(printf '%s\n' '1 28153210 32831 0 0 0' '2 28153210 32762 2 116 0' '3 28153210 32532 2 114 0' '4 28153210 32784 2 116 0' '5 28153210 103807 22 118 0') double-independent.out
python triple-stable-forms.py
python triple-sample-verify.py
for base in 2-0 3-24 6-8; do
  ./triple-split "${base%-*}" "${base#*-}" | tee "triple-split-$base.out"
  grep -q 'settings 42233350 .* hits119 0' "triple-split-$base.out"
  ./triple-split-verify "${base%-*}" "${base#*-}" | tee "triple-split-verify-$base.out"
  grep -q '42233350 hits 0' "triple-split-verify-$base.out"
  ./triple-stable "$base"
  ./triple-stable-bitplane "$base"
done
for check in triple-stable-rollup triple-stable-bitrollup; do
  python "$check.py" | tee "$check.out"
  test "$(grep -c "'shards': 246, 'settings': 858672906, 'hits': 0" "$check.out")" = 3
done
echo 'Verified: the maximum is 118.'
