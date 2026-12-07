#!/usr/bin/env bash
set -euo pipefail
mkdir -p genus2-double89-shards
exec 9>genus2-double89-shards.lock
flock -n 9 || exit 0
python - <<'PY' | xargs -r -n4 -P2 bash -c 'name="genus2-double89-shards/$1-$2-$3-$4"; if [ ! -s "$name" ]; then ./genus2-double89 "$@" > "$name.work" && mv "$name.work" "$name"; fi' _
from itertools import product
from pathlib import Path
for i,t,z in product(range(6),range(5),(1,3)):
 for c in range(89) if t==4 else ((z,) if t==3 else (0,)):
  path=Path("genus2-double89-shards",f"{i}-{t}-{z}-{c}")
  if not path.exists() or not path.stat().st_size: print(i,t,z,c)
PY
