#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for d in -1 1; do
    for obj in lo4 2026EO; do
        python orbit_check.py "$obj" --clones 40 --years 1000 --dt 4 --direction "$d" --output "$obj-m4-$d.npz"
    done
    python orbit_check.py lo4 --clones 40 --years 1000 --dt 2 --cadence .25 --mode whfast --direction "$d" --output "lo4-w2-$d.npz"
    python orbit_check.py 2024YM5 --clones 256 --years 1200 --dt 4 --cadence .25 --direction "$d" --output "ym5-m4-$d.npz"
    python orbit_check.py 2024YM5 --clones 128 --years 1200 --dt 2 --cadence .25 --direction "$d" --output "ym5-m2-$d.npz"
    python orbit_check.py 2024YM5 --clones 48 --years 1000 --dt 3 --cadence .25 --mode trace --direction "$d" --output "ym5-trace-$d.npz"
    python orbit_check.py 2024YM5 --clones 12 --years 800 --dt 4 --cadence .25 --mode ias15 --direction "$d" --output "ym5-ias-$d.npz"
done
python analyze.py
