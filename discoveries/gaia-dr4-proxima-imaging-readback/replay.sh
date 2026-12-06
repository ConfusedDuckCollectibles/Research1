#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")"
test -f gaia.pdf || curl -fL https://arxiv.org/pdf/2612.03619v1 -o gaia.pdf
test -f orbits.csv || curl -fL https://zenodo.org/api/records/23489011/files/GNSD_photocentric_orbits_table.csv/content -o orbits.csv
python read_figure.py
python independent.py
python geometry.py
python fitsets.py
python fitsets.py complete-projections.tsv
python cluster.py
python joint.py
