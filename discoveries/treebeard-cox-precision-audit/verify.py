"""Compare published confidence limit widths with model-based Cox information bounds."""
import csv
import math
from pathlib import Path
from statistics import NormalDist

z = NormalDist().inv_cdf(0.975)
with Path(__file__).with_name("estimates.csv").open() as f:
    for row in csv.DictReader(f):
        d = int(row["lbbap_events"]) + int(row["rvp_events"])
        n = int(row["lbbap_n"]) + int(row["rvp_n"])
        hr, lo, hi = (float(row[k]) for k in ("hazard_ratio", "ci_lo", "ci_hi"))
        largest_published_width = math.log((hi + .005) / (lo - .005))
        min_width = 4 * z / math.sqrt(d)
        d_needed = math.ceil((4 * z / largest_published_width) ** 2)
        farthest_from_null = max(abs(math.log(hr + .005)), abs(math.log(hr - .005)))
        lr_max = d * farthest_from_null**2 / 4
        p_min = math.erfc(math.sqrt(lr_max / 2))
        assert largest_published_width < min_width
        assert lr_max < z**2  # The model-based LR interval must include HR=1.
        print(f"{row['analysis']:12s} {row['endpoint']:25s} {d:3d}/{n} events; "
              f"rounded width <= {largest_published_width:.5f}; min width {min_width:.5f}; "
              f"requires >= {d_needed} events; asymptotic LR p >= {p_min:.4f}")
