#!/usr/bin/env python3
"""Estimate initial vx directly from released positions, without galpy."""
import csv
import sys
from pathlib import Path

import numpy as np

p = Path(sys.argv[1])
with (p/"labels.csv").open(encoding="utf-8-sig") as f:
    rows = list(csv.DictReader(f))
n = np.load(p/"orbits.npz", allow_pickle=False)
assert np.array_equal([float(r["id"]) for r in rows], n["cluster_ids"])
a = n["positions_median_pc"][:5, :, 0].astype(float)
t = n["lookback_myr"][:5].astype(float)
# Polynomial differentiation weights approximate d/d(-lookback) at t=0.
weights = np.linalg.solve(np.array([t**i for i in range(5)]), [0,-1,0,0,0])
km_per_pc = 3.085677581491367e13
seconds_per_Myr = 365.25*86400*1e6
vx = (weights @ a) * km_per_pc / seconds_per_Myr
u = np.array([float(r["U"]) for r in rows])
print("Archive minus catalog heliocentric U: median %.5f km/s" % np.median(vx-u))
print("Median absolute residual vs U-11.1: %.5f km/s" % np.median(abs(vx-(u-11.1))))
print("Median absolute residual vs U+11.1: %.5f km/s" % np.median(abs(vx-(u+11.1))))
assert abs(np.median(vx-u)+11.1) < .05
