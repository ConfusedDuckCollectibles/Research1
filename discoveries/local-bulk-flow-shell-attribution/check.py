"""Exact and direct-quadrature checks for the finite-shell attribution note."""
from fractions import Fraction as F
from math import isclose, sqrt


def exact_mean(source_radius, mass, sphere_radius=F(1)):
    r, m, R = map(F, (source_radius, mass, sphere_radius))
    return m * r / max(r, R) ** 3


def center(source_radius, mass):
    return F(mass) / F(source_radius) ** 2


def surface_quadrature(r, m, R=1.0, n=32768):
    # Average grad(m/|x-y|) = sphere surface integral of potential*n / volume.
    # Coordinates: source at +z; u is cos(angle from +z).
    total = 0.0
    for i in range(n + 1):
        u = -1.0 + 2.0 * i / n
        weight = 1 if i in (0, n) else 4 if i % 2 else 2
        total += weight * u / sqrt(R * R + r * r - 2.0 * R * r * u)
    return m * total / (R * n)


for r in (F(1, 4), F(1, 2), F(3, 4), F(5, 4), F(2), F(3)):
    assert isclose(surface_quadrature(float(r), 1.0), float(exact_mean(r, 1)),
                   rel_tol=1e-11, abs_tol=1e-11)

near = exact_mean(F(3, 2), F(9, 10))
interior = exact_mean(F(1, 2), F(6, 5))
distant = exact_mean(F(3), F(27, 5))
assert near == F(2, 5)
assert interior == distant == F(3, 5)
assert near + interior == near + distant == 1
assert center(F(1, 2), F(6, 5)) / interior == 8

a = surface_quadrature(1.5, 0.9) + surface_quadrature(0.5, 1.2)
b = surface_quadrature(1.5, 0.9) + surface_quadrature(3.0, 5.4)
assert isclose(a, 1.0, abs_tol=1e-11)
assert isclose(b, 1.0, abs_tol=1e-11)
assert isclose(a, b, abs_tol=1e-11)
print("Interior point at half radius: center / sphere mean = 8")
print("Both configurations: measured shell = 2/5, total = 1.")
print("Actual interior contribution: 3/5 in one, 0 in the other.")
print("Exact arithmetic and independent surface integration agree.")
