#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
z="${1:?exact rational simple branch count (1 or 3)}"
field="${2:?field index (1 or 2)}"
p="${3:?number of OpenMP threads}"
start="${4:-0}"; stop="${5:-5601}"; step="${6:-128}"
build="shards-z${z}-field${field}"
source=high61_shard.cpp
if [[ "${SCAN_VARIANT:-plain}" == pair ]]; then source=high61_pairs.cpp; build="$build-pair"; fi
mkdir -p "$build"
bad=$(((11-z)/2))
if [[ $field -eq 1 ]]; then flags=(-DNS=2 -DAUX=5); else flags=(-DNS=3 -DREVERSE -DAUX=6); fi
build="${SHARD_DEST:-$build}"
mkdir -p "$build"
"${CXX:-c++}" -std=c++20 -O3 -fopenmp -DMAXBAD="$bad" -DMINBAD="$bad" "${flags[@]}" "$source" -o "$build/high"
cd "$build"
for ((lo=start;lo<stop;lo+=step)); do
 hi=$((lo+step))
 if ((hi>stop)); then hi="$stop"; fi
 name="$(printf '%04d-%04d' "$lo" "$hi")"
 [[ -s "$name.out" ]] && continue
 OMP_NUM_THREADS="$p" ./high "$lo" "$hi" > "$name.part"
 python3 - "$name.part" "$((hi-lo))" <<'PY'
from pathlib import Path
import re,sys
p=Path(sys.argv[1])
n=0
last=""
for line in p.open():
    if line.startswith("candidate "):
        assert not last
        n+=1
    else:
        assert not last
        last=line
m=re.fullmatch(r"tasks (\d+) frames (\d+) raw (\d+) smooth (\d+)\n",last)
a,b,c,d=map(int,m.groups())
assert int(sys.argv[2])==a and b>0 and c>=d==n
PY
 mv "$name.part" "$name.out"
 echo "completed $build $name"
done
