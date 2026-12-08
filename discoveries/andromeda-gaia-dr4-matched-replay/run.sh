#!/usr/bin/env bash
set -euo pipefail
# Optional dependency for the last section only: checked-out public Python port.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
g++ -O3 -fopenmp -std=c++17 evolve.cpp -o evolve
python make_scenarios.py 10000
python make_scenarios.py 10000 alt
for f in *.bin; do
  ./evolve "$f" .002 10.22712 20 20 0 0 > "${f%.bin}.res"
done
./evolve gaia.bin .001 10 20 20 0 0 > gaia_replay.res
./evolve gaia.bin .001 10.22712 20 20 0 0 > gaia_tphys.res
./evolve gaia.bin .001 10.22712 20 20 1 0 > gaia_clip.res
./evolve gaia.bin .002 10.22712 20 20 1 1 > gaia_clip_update.res
./evolve gaia_table4_both.bin .001 10 20 20 0 0 > table4_replay.res
python summarize.py
if [[ -n "${PORT_REPO:-}" ]]; then
  export PYTHONPATH="$PORT_REPO${PYTHONPATH:+:$PYTHONPATH}"
  for n in gaia nfw_total_03 gaia_table4_both swap_dec_only; do
    python port_check.py "$n"
  done
fi
