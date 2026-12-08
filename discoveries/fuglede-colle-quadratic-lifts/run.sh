#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 orbits.py > "$work/orbits"
python3 orbit_full.py > "$work/orbits-full"
diff -u "$work/orbits" "$work/orbits-full"
g++ -std=c++20 -O3 fast.cpp -o "$work/fast"
g++ -std=c++20 -O3 verify.cpp -o "$work/verify"
"$work/fast" < "$work/orbits" > "$work/fast.out"
"$work/verify" < "$work/orbits-full" > "$work/verify.out"
diff -u reference-fast.txt "$work/fast.out"
diff -u reference-allpairs.txt "$work/verify.out"
diff -u <(grep -v '^checked' "$work/fast.out") <(grep -v '^allpairs' "$work/verify.out")
g++ -std=c++20 -O3 support.cpp -o "$work/support"
"$work/support" < "$work/orbits" > "$work/support.out"
diff -u reference-support.txt "$work/support.out"
awk '$1!=0 && $4<16 {n++; s+=$2} END {exit !(n==35 && s==38096)}' "$work/support.out"
python3 check_example.py
python3 - "$work/verify.out" <<'PY'
import sys
from collections import Counter
c=Counter()
for l in open(sys.argv[1]):
 k,*v=l.split(); v=list(map(int,v));c[k]+=1
 if k=='product':c['twists']+=v[0]
 if k=='universal':c['twists']+=v[1]
 if k=='enumerated':
  c['twists']+=v[1];c['covers']+=v[2];c['masks']+=v[3];c['minimal']+=v[4]
 if k=='allpairs':c['pairs']+=v[1]
assert c==dict(product=1,universal=28,enumerated=42,allpairs=42,twists=65536,covers=2165788,masks=138258,minimal=17383,pairs=21385051),c
print(dict(c))
PY
