#!/usr/bin/env bash
# Finalize the independent geometry census as soon as both complete sweeps land.
set -euo pipefail
cd "$(dirname "$0")"
z="$1"
[[ "$z" = 0 || "$z" = 2 ]]
exec 8>".geometry-z$z-final.lock"
flock -n 8 || exit 4
if [ -s "geometry-z$z-complete.log" ]; then
  cat "geometry-z$z-complete.log"
  exit
fi
# Check filenames and bounds first; do not race a partial final shard.
python3 - "$z" <<'PY'
from pathlib import Path
from checkpoint58 import locate
import sys
z=sys.argv[1]
for f in (1,2):
    root=Path(f'z{z}-f{f}')
    for lo in range(0,5601,64):
        hi=min(lo+64,5601)
        p=locate(root,f'{lo:04d}-{hi:04d}')
        if not p.exists() or not p.stat().st_size:
            sys.exit(f'Geometry z={z} field={f} incomplete at {lo}:{hi}')
PY
tmp="geometry-z$z-early.part"
bash geometry-verify58-two.sh "$z" >"$tmp"
mv "$tmp" "geometry-z$z-complete.log"
cat "geometry-z$z-complete.log"
