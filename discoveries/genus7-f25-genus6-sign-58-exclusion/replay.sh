#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" = smoke ]]; then
  tmp="$(mktemp -d)"
  trap 'rm -rf "$tmp"' EXIT
  mkdir "$tmp/geometry"
  cp geometry/*.{cpp,hpp,py,sh} "$tmp/geometry/"
  for z in 0 2; do cp -r "geometry/z$z-arith" "$tmp/geometry/"; done
  bash "$tmp/geometry/build.sh"
  bash "$tmp/geometry/smoke.sh"
  exit
fi
[[ "${1:-}" = full ]] || { echo 'usage: bash replay.sh smoke|full' >&2; exit 2; }
exec 9>.full58.lock
flock -n 9 || exit 4
th="${GEOMETRY_THREADS:-4}"
bash arithmetic.sh
bash geometry/build.sh
cd geometry
# The smoke test has its own working copy; do not mix eight-task shards into full.
for z in 10 8 6 4; do
  bash shard58.sh "$z" 1 "$th"
  bash shard58.sh "$z" 2 "$th"
  if ((z>=8)); then
    bash check-high.sh "$z"
  else
    bash geometry-verify58.sh "$z" >"geometry-z$z-complete.part"
    mv "geometry-z$z-complete.part" "geometry-z$z-complete.log"
    python3 phase58-selective.py "$z" --threads "${RAY_THREADS:-4}" --canonical-profile \
       --first-rows 24 --dual-solver --reference-binary ray58-mask --direct-binary direct58-paired
    python3 verify58.py "$z" >"phase-z$z-complete.part"
    mv "phase-z$z-complete.part" "phase-z$z-complete.log"
  fi
done
bash shard-two58.sh 1 "$th" 0 5601 64 .
TIGHT_TWO=1 bash shard-two58.sh 2 "$th" 0 5601 64 .
bash resume-low-mask-sealed.sh
python3 verify-58-milestone.py --require-complete
python3 audit-phase58-subshards.py 0 --last 0
python3 audit-phase58-subshards.py 2 --last 0
