#!/usr/bin/env bash
# Checkpoint each branch once its solver finishes; independent branches do not wait on one another.
set -euo pipefail
cd "$(dirname "$0")"
exec 8>.ray-fast-run.lock
flock -n 8 || exit 4
common=(--follow --canonical-profile --dual-solver --first-rows 24 --reference-binary ray58-mask --direct-binary direct58-paired --piece-size 640 --threads "${RAY_THREADS:-2}")
kids=()
for z in 0 2; do
  [[ ! -s "phase-z$z-complete.log" ]] || continue
  (
    python3 phase58-selective.py "$z" "${common[@]}" >>"phase-z$z-certified.log" 2>&1
    bash stage58-geometry.sh "$z"
    bash finalize58-branch.sh "$z"
  ) &
  kids+=("$!")
done
status=0
for k in "${kids[@]}"; do wait "$k" || status=1; done
exit "$status"
