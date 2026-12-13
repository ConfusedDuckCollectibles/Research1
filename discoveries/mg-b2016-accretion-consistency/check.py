#!/usr/bin/env python3
"""Reproduce printed-input consistency checks for MG B2016+112."""
from math import isclose, log

# Huyan et al. (2026), Table 2 and sections 4.2.1–4.2.2.
# Tuple: image, external-lens model magnification, published mass
# lower limit (solar masses), lensed UV lambda*L_lambda (erg/s),
# published UV and X-ray Eddington figures.
rows = [
    ("A", 2, 5.5e6, 4.3e44, 0.47, 0.9),
    ("B", 2, 6.3e6, 5.3e44, 0.51, 1.6),
    ("C", 350, 4.8e6, 3.5e44, 0.04, 0.5),
]
# Schwartz et al. (2026), Figure 2 discussion and Table 2.
# Source 1 is C; source 2 is A+B.
wide1, wide2 = 3.6e42, 8.3e44
gamma1, gamma2 = 2.54, 1.46
# Huyan et al., section 4.2.2.
quoted1, quoted2 = 1.0e43, 4.3e43

def analytic(gamma, lo, hi):
    p = 2 - gamma
    return log(hi / lo) if abs(p) < 1e-12 else (hi**p - lo**p) / p

def midpoint(gamma, lo, hi, steps=100000):
    h = (hi - lo) / steps
    return h * sum((lo + (i + 0.5) * h)**(1 - gamma)
                   for i in range(steps))

def narrow_fraction(gamma, integral=analytic):
    return integral(gamma, 2, 10) / integral(gamma, 2, 30)

def edd(luminosity, bolometric_correction, mass):
    return luminosity * bolometric_correction / (1.26e38 * mass)

if __name__ == "__main__":
    # Independent midpoint quadrature checks the closed-form band integral.
    for g in (gamma1, gamma2, 1.07, 0.71, 1.7, 2.0):
        assert isclose(narrow_fraction(g), narrow_fraction(g, midpoint),
                       rel_tol=1e-8)
    for name, wide, gamma, quoted in (
        ("1 (C)", wide1, gamma1, quoted1), ("2 (A+B)", wide2, gamma2, quoted2)
    ):
        base = wide * narrow_fraction(gamma)
        print(f"Source {name}: fraction {narrow_fraction(gamma):.6f}; "
              f"narrow normalization floor {base:.4e} erg/s; "
              f"floor / quoted {base / quoted:.4f}")
    floor2 = wide2 * narrow_fraction(gamma2)
    assert floor2 > 8 * quoted2
    assert wide2 * narrow_fraction(0.71) > 4 * quoted2
    # Find the index needed to produce the published ratio with zero absorption.
    lo, hi = -3.0, 3.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if narrow_fraction(mid) < quoted2 / wide2:
            lo = mid
        else:
            hi = mid
    print(f"Source 2 index needed with no attenuation: {(lo+hi)/2:.4f}")
    print("Image  UV printed  UV literal   X-ray printed  X-ray literal")
    for label, mu, mass, uv, reported_uv, reported_x in rows:
        literal_uv = edd(uv / mu, 3.81, mass)
        literal_x = edd(quoted1 if label == "C" else quoted2, 30, mass)
        print(f"{label:5}  {reported_uv:10.3f}  {literal_uv:10.4f}"
              f"   {reported_x:13.3f}  {literal_x:13.4f}")
    assert isclose(edd(quoted2, 30, rows[0][2]), 1.86147186147186)
