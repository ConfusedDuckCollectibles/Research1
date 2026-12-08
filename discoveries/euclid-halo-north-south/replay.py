"""Standard-library replay of Euclid DR1 printed summaries, not a shear refit."""
import csv
from math import erfc, fsum, sqrt
from pathlib import Path

with Path(__file__).with_name("figure-inputs.csv").open() as f:
    rows = list(csv.DictReader(f))

def combined(sample):
    errors = [(float(r["plus"]) + float(r["minus"])) / 2 for r in sample]
    weights = [s**-2 for s in errors]
    norm = fsum(weights)
    estimate = fsum(float(r["fh"]) * w for r, w in zip(sample, weights)) / norm
    diagonal_sd = 1 / sqrt(norm)
    # Cauchy-Schwarz bounds each off-diagonal covariance by s_i * s_j.
    max_sd = fsum(w * s for w, s in zip(weights, errors)) / norm
    return estimate, diagonal_sd, estimate / diagonal_sd, max_sd, estimate / max_sd

early = [r for r in rows if r["class"] == "early"]
late = [r for r in rows if r["class"] == "late"]
assert len(early) == len(late) == 9
assert 0.144 < combined(early)[0] < 0.147
assert 0.099 < combined(late)[0] < 0.103
assert combined(early)[4] > 3.5
for name, sample in (
    ("early, all bins", early), ("late, all bins", late),
    ("late, z<0.4", [r for r in late if float(r["zhi"]) <= 0.4]),
    ("late, z>=0.4", [r for r in late if float(r["zlo"]) >= 0.4]),
):
    x, diag, z, max_sd, floor = combined(sample)
    print(f"{name}: fh={x:.6f}, diagonal sigma={diag:.6f}, "
          f"z={z:.4f}, max sigma={max_sd:.6f}, z floor={floor:.4f}")

for name, x, s in (("early", 0.015, 0.035), ("late", 0.430, 0.102)):
    print(f"{name} north-south: z={x/s:.6f}, p={erfc(x/s/sqrt(2)):.8g}, "
          f"Gaussian 95% interval=({x-1.96*s:.5f}, {x+1.96*s:.5f})")
round_lo, round_hi = 0.4295 / 0.1025, 0.4305 / 0.1015
assert round_lo > 4
print(f"late north-south, rounding envelope: {round_lo:.4f} to {round_hi:.4f} sigma")
# Even perfect positive cross-sample correlation leaves the marginal SD difference.
zmax = (0.145 - 0.100) / (0.051 - 0.015)
zmax_round = (0.1455 - 0.0995) / (0.0505 - 0.0155)
print(f"early-vs-late all-sky contrast: z at most {zmax:.4f}; "
      f"at most {zmax_round:.4f} with rounding")
