#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export OPENBLAS_NUM_THREADS=1
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
python3 check.py | tee "$d/check.out"
python3 independent.py | tee "$d/independent.out"
cmp check.out "$d/check.out"
cmp independent.out "$d/independent.out"
