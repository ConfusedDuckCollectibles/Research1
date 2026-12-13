#!/usr/bin/env python3
"""Compare the reported seismic periods to independent optical ephemerides."""
from datetime import date
from decimal import Decimal, getcontext
from itertools import product

getcontext().prec = 40
D = Decimal
C = D("299792.458")                          # km/s
V = D("32")                                 # generous surface-to-SSB bound
BIN = D("32e-9")                             # approximate cited Fourier step
MJD = date(1858, 11, 17)
DATES = [D((date(y, 1, 1) - MJD).days) for y in (2017, 2018)]
# Period (s), reference epoch (MJD), Pdot (s/s), allowed halfwidth
# on P and Pdot, reported seismic orbital period (min). The Pdot
# interval is three quoted standard deviations for J1539; for J2243
# it is widened to include either sign and the displayed uncertainty.
ROWS = (
    ("J1539", "414.7915404", "58305.1827886", "-2.373e-11",
     "0.0000087", "1.5e-13", "6.90851"),
    ("J2243", "527.934814", "59053.3448643", "0",
     "0.000129", "2.2e-11", "8.79521"),
)

def band(row):
    tag, *recs = row
    p, epoch, deriv, sigp, sigd, obs = map(D, recs)
    ps = [p + sp * sigp + (deriv + sd * sigd) * (t - epoch) * 86400
          for t, sp, sd in product(DATES, (-1, 1), (-1, 1))]
    dop = ((1 + V / C) / (1 - V / C)).sqrt()
    expected = 2 / max(ps) / dop, 2 / min(ps) * dop
    # Fair comparison: accept the paper's interpretation of its
    # listed period as the orbital period, rather than raw period.
    off = D("0.000005")
    reported = 2 / (60 * (obs + off)), 2 / (60 * (obs - off))
    separation = reported[0] - expected[1]
    # Independent rearrangement via minimum speeds needed to bridge
    # the pair of closest band edges, before applying detector motion.
    f_ratio = reported[0] / (2 / min(ps))
    speed_needed = C * (f_ratio * f_ratio - 1) / (f_ratio * f_ratio + 1)
    assert speed_needed > V and separation > 0
    return tag, ps, expected, reported, separation, speed_needed

def print_band(row):
    tag, ps, expected, reported, separation, speed_needed = band(row)
    asmhz = lambda q: " to ".join(f"{1_000*x:.8f}" for x in q)
    print(f"{tag}: optical P over 2017 {min(ps):.8f} to {max(ps):.8f} s")
    print(f"  detector-frame 2/P range [{asmhz(expected)}] mHz")
    print(f"  paper period implies [{asmhz(reported)}] mHz")
    print(f"  remaining gap {separation*1_000_000:.6f} microHz,"
          f" {separation/BIN:.2f} nominal Fourier steps")
    print(f"  minimum speed to bridge gap {speed_needed:.2f} km/s")

if __name__ == "__main__":
    for row in ROWS:
        print_band(row)
    # Figure labels are internally inconsistent with Table 4:
    # read their printed orbital periods, not the unit on the frequency label.
    for row, fig_period in zip(ROWS, ("6.908506", "8.797489")):
        fig_row = (row[0] + " figure", *row[1:-1], fig_period)
        print_band(fig_row)
    gap1539 = band(ROWS[0])[4]
    gap2243 = band(ROWS[1])[4]
    assert gap1539 > D("2.75e-6") and gap2243 > D("1.17e-6")
    # Rounding the reference orbital period by one stated bin:
    p = D(ROWS[0][1])
    print(f"One J1539 Fourier step corresponds to {1000*p*p*BIN/2:.3f} ms in P")
    print(f"HM Cnc: quadrupole period at 321.5 s orbit = {321.5/2:.2f} s;"
          f" reported seismic signal period {5.33920*60:.3f} s")
