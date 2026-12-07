#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python witness160.py
python weil89.py | tee weil89.out
grep -Fxq '162 (x + 18)**4 []' weil89.out
grep -Fxq '161 count 2' weil89.out
python elliptic89.py
python hermitian89-enum.py 1 2 4 8
python hermitian89-rankgate.py 1 2 3 4
g++ -O3 -std=c++17 hermitian89-short-general.cpp -o hermitian89-short-general
cat > expected-short.out <<'EOF'
r 1 counts degree1 484 maximal2 528 R12 0 R22 0 leftover 0
r 2 counts degree1 6928 maximal2 23152 R12 0 R22 0 leftover 0
r 3 counts degree1 15232 maximal2 18816 R12 18432 R22 18432 leftover 0
r 4 counts degree1 7104 maximal2 17472 R12 20352 R22 6016 leftover 5376
EOF
for r in 1 2 3 4; do
  python - "$r" <<'PY' > "short-r$r.in"
import sys,json
from pathlib import Path
for i,H in enumerate(json.loads(Path(f'hermitian89-r{sys.argv[1]}-rankgate.json').read_text())):
 print(i,*(x for row in H for pair in row for x in pair))
PY
  ./hermitian89-short-general "$r" < "short-r$r.in" > "short-r$r.out"
  tail -1 "short-r$r.out"
done | tee short-summary.out
diff -u expected-short.out short-summary.out
python hermitian89-r4.py
python hermitian89-invol.py | tee involutions.out
grep -Fxq 'remaining W {(0,): 384}' involutions.out
grep -Fxq 'remaining W {(): 192}' involutions.out
python hermitian89-hard-orders.py | tee all-orders.out
grep -Fxq 'remaining W {(): 192}' all-orders.out
python hard-kernel89.py
for src in theta89-mod theta89-mod-direct; do
 g++ -O3 -std=c++17 "$src.cpp" -o "$src"
 "./$src" | tee "$src.out"
 grep -Fxq 'phase choices 8192, Schottky zero 0, nonzero 8192' "$src.out"
done
python genus2-elliptic-route.py
python genus2-bases89.py
python genus2-dedup89.py
python - <<'PY' > genus2-89-dedup.in
import json
from pathlib import Path
D=json.loads(Path('genus2-89-dedup.json').read_text())
assert len(D)==6
for f,roots,group in D:print(*f)
PY
if [ "${1:-}" = "--core-only" ]; then
 echo 'Core check passed; cover searches were not run.'
 exit
fi
g++ -O3 -mavx2 -std=c++17 elliptic-cover89.cpp -o elliptic-cover89
for b in 0 1 2; do
 bash resume-elliptic89.sh "$b"
 python cover89-rollup.py "elliptic89-shards-$b" --complete
done
g++ -O3 -mavx2 -std=c++17 genus2-double89.cpp -o genus2-double89
bash resume-genus2-double89.sh
python genus2-cover-rollup.py
echo 'Replayed: the maximum is 160.'
