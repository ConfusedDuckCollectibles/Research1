#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
z="$1"; f="$2"; threads="$3"
lo0="${4:-0}"; end="${5:-5601}"; step="${6:-64}"
case "$z" in 0|2|4|6|8|10) ;; *) exit 2;; esac
bad=$(((14-z)/2))
case "$f" in
 1) src=high58.cpp; args=(-DNS=2 -DAUX=5);;
 2) src=high58-pairs.cpp; args=(-DNS=3 -DREVERSE -DAUX=6);;
 *) exit 2;;
esac
d="z$z-f$f"
mkdir -p "$d"
"${CXX:-g++}" -std=c++20 -O3 -fopenmp -DMAXBAD="$bad" -DMINBAD="$bad" "${args[@]}" "$src" -o "$d/high"
for ((lo=lo0;lo<end;lo+=step)); do
 hi=$((lo+step)); if ((hi>end));then hi="$end";fi
 name="$d/$(printf '%04d-%04d' "$lo" "$hi")"
 [[ -s "$name.out" ]] && continue
 OMP_NUM_THREADS="$threads" "$d/high" "$lo" "$hi" >"$name.part"
 python3 - "$name.part" "$((hi-lo))" <<'PY'
from pathlib import Path
import re,sys
rows=Path(sys.argv[1]).read_text().splitlines()
assert all(a.startswith('candidate N 58 A ') for a in rows[:-1])
n,f,r,s=map(int,re.fullmatch(r'tasks (\d+) frames (\d+) raw (\d+) smooth (\d+)',rows[-1]).groups())
assert n==int(sys.argv[2]) and f>0 and r>=s==len(rows)-1
PY
 mv "$name.part" "$name.out"
 echo "$name $(tail -1 "$name.out")"
done
