#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
hash=3bcb77324a7770c44f64b785d67d8da0f003113451575e06ca24852c7e5084f3
if ! test -f perfect15.direct; then
  curl --fail --location https://arxiv.org/src/0806.2513v3/anc/perfect15 -o perfect15.direct.download
  printf '%s  perfect15.direct.download\n' "$hash" | sha256sum -c -
  mv perfect15.direct.download perfect15.direct
fi
printf '%s  perfect15.direct\n' "$hash" | sha256sum -c -
for x in kernels support9 support9-orbits parity9 covers9 covers9-replay masks9-native masks9-check; do
  g++ -std=c++20 -O3 "$x.cpp" -o "$x"
done
./kernels > kernels-direct.txt 2>kernels-direct.log
./kernels walsh > kernels-walsh.txt 2>kernels-walsh.log
cmp kernels-direct.txt kernels-walsh.txt
cmp kernels-direct.log kernels-walsh.log
diff -u <(printf '6 305\n7 48\n8 17\n9 3\n11 1\n') <(awk '$1 >= 6' kernels-direct.log)
./support9 6 60000 0 > rank9-d6.txt 2> rank9-d6.log &
p6=$!
./support9 7 60000 0 > rank9-d7.txt 2> rank9-d7.log &
p7=$!
./support9 8 12000 0 > rank9-d8.txt 2> rank9-d8.log &
p8=$!
python3 kernel-symmetries.py 9 > kernel-symmetries-9.txt
./support9-orbits 9 8000 > rank9-d9-orbits.txt 2>rank9-d9-orbits.log
wait "$p6"; wait "$p7"; wait "$p8"
grep -F 'FINAL 6 seen=305 ' rank9-d6.log
grep -F 'FINAL 7 seen=6096 ' rank9-d7.log
grep -F 'FINAL 8 seen=183515 ' rank9-d8.log
test "$(grep -c 'raw 788035 ' rank9-d9-orbits.log)" -eq 3
grep -F 'cumulative 22533 ' rank9-d9-orbits.log
python3 rank9-classes.py rank9-d6.txt rank9-d7.txt rank9-d8.txt rank9-d9-orbits.txt
mv rank9-classes.json rank9-classes-all.json
python3 - <<'PY'
import json
rows=json.load(open('rank9-classes-all.json'))
with open('class-candidates.txt','w') as f:
    for i,r in enumerate(rows):
        print(i,int(any(k.endswith(':0') for k in r['counts'])),*r['K'],file=f)
PY
./parity9 100000 > parity9.txt
python3 check-covers.py
python3 verify-frontier.py
python3 verify-complete-covers.py > census-67/cover-replay.log
test "$(grep -c ' VERIFIED ' census-67/cover-replay.log)" -eq 36
ids="$(awk '{print $1}' census-67/cover-replay.log)"
(cd census-67 && python3 ../verify-all-pair-masks.py $ids > pair-replay.log)
test "$(grep -c ' verified ' census-67/pair-replay.log)" -eq 36
echo 'Verified 36 exact fiber-pair classes and 174 support certificates'
