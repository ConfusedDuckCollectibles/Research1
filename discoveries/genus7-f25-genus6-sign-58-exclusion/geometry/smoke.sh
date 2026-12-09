#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
# Check an independently generated 8-task shard in both field presentations.
# The presentations rank normalized B differently; do not compare individual shard counts.
bash shard-two58.sh 1 2 256 264 8 .
TIGHT_TWO=1 bash shard-two58.sh 2 2 256 264 8 .
for z in 0 2; do
  zcat z"$z"-f1/0256-0264.out.gz | ./canonical58 > low-"$z"-first.keys 2> low-"$z"-first.log
  zcat z"$z"-f2/0256-0264.out.gz | ./canonical58 --alternate > low-"$z"-second.keys 2> low-"$z"-second.log
  sha256sum low-"$z"-{first,second}.keys
  python3 phase58-selective.py "$z" --input-dir z"$z"-f1 --output pilot-"$z" --step 8 --start 256 --stop 264 --first-rows 24 --canonical-profile --dual-solver --reference-binary ray58-mask --direct-binary direct58-paired --threads 2
  python3 audit-phase58-subshards.py "$z" --root pilot-"$z"
done
