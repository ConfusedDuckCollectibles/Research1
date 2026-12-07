#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")" && pwd)"
t="$(mktemp -d)"
trap 'rm -rf "$t"' EXIT
cd "$t"
cp "$root/hermitian-vectors.json" .
python "$root/witness-67.py"
python "$root/weil.py" | tee weil.out
test "$(wc -l < weil.out)" -eq 6
python "$root/cm-order-certificate.py"
python "$root/verify-hermitian-vectors.py"
for f in elliptic-cover verify-elliptic-cover genus2-base genus2-dedup covers-odd-model covers-even-model; do
    c++ -O3 -std=c++17 "$root/$f.cpp" -o "$f"
done
./elliptic-cover > elliptic.out
./verify-elliptic-cover | tee elliptic-independent.out
test "$(grep -c '^summary' elliptic.out)" -eq 8
test "$(grep -c '^candidate' elliptic.out)" -eq 1682
./genus2-base > genus2.out
./genus2-dedup < genus2.out | tee genus2-dedup.out
grep -qx 'distinct genus2 models 3' genus2-dedup.out
python "$root/genus2-replay.py"
sed 's/n1!=48\&\&n1!=50/n1!=49/; s/(n1==48\&\&n2==790)||(n1==50\&\&n2==758)/(n1==49\&\&n2==775)/; s/type<=6/type<=5/' "$root/genus2-base.cpp" > genus2-base-49.cpp
c++ -O3 -std=c++17 genus2-base-49.cpp -o genus2-base-49
./genus2-base-49 > genus2-49.out
./genus2-dedup < genus2-49.out | tee genus2-dedup.out
grep -qx 'distinct genus2 models 1' genus2-dedup.out
python "$root/genus2-replay.py"
./covers-odd-model | tee odd.out
./covers-even-model | tee even.out
sed 's/V{0,1,0,21,0,1},V{1,12,11,28,0,2}/V{1,7,18,6,0,2}/' "$root/covers-odd-model.cpp" > covers-odd-model-49.cpp
c++ -O3 -std=c++17 covers-odd-model-49.cpp -o covers-odd-model-49
./covers-odd-model-49 | tee odd-49.out
if grep -q '^target ' odd.out odd-49.out even.out; then exit 1; fi
for n in 50 48 480 49; do
    python "$root/verify-genus2-covers.py" "$n" > "verify-$n.out" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
grep -qx '50 1465082 21493 38 66 0' verify-50.out
grep -qx '48 1465082 8385 10 66 0' verify-48.out
grep -qx '480 1465082 7517 8 66 0' verify-480.out
grep -qx '49 1465082 13439 10 66 0' verify-49.out
cat verify-50.out verify-48.out verify-480.out verify-49.out
echo 'All replay checks passed.'
