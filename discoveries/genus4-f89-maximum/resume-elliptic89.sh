#!/usr/bin/env bash
set -euo pipefail
k="${1:?base 0, 1, or 2}"
d="elliptic89-shards-$k"
mkdir -p "$d"
exec 9>"$d.lock"
flock -n 9 || exit 1
export k d
python - <<'PY' | xargs -r -n5 -P2 bash -c 'name="$d/$1-$2-$3-$4-$5"; if [ ! -s "$name" ]; then ./elliptic-cover89 "$@" "$k" > "$name.work" && mv "$name.work" "$name"; fi' _
from itertools import product
from pathlib import Path
import os
def todo(*key):
 path=Path(os.environ["d"], "-".join(map(str,key)))
 if not path.exists() or not path.stat().st_size: print(*key)
for twist,z,c3 in product((0,1),(1,3),range(89)):todo(twist,4,z,c3,z)
for twist,z,c3,c4 in product((0,1),(1,3),range(89),range(89)):todo(twist,5,z,c3,c4)
PY
