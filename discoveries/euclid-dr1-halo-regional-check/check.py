"""Recompute nominal Gaussian checks from Csizi et al., arXiv:2612.06413v1 §5.2."""
from decimal import Decimal as D
from math import erfc, sqrt

# Printed north minus south contrasts and their printed uncertainties.
early, late = (D("0.015"), D("0.035")), (D("0.430"), D("0.102"))
z_95 = D("1.959963984540054")

def p_two_sided(z):
    return erfc(float(abs(z)) / sqrt(2))

for label, (value, standard_error) in (("early", early), ("late", late)):
    z = value / standard_error
    print(f"{label}: z={z:.9f}, p={p_two_sided(z):.10g}, "
          f"95%=[{value-z_95*standard_error:.9f}, {value+z_95*standard_error:.9f}]")
assert early[0] < early[1]
assert late[0] > 4 * late[1]
assert (late[0]-D(".0005")) > 4 * (late[1]+D(".0005"))

contrast = late[0] - early[0]
max_se = late[1] + early[1]  # Cauchy-Schwarz, without cross-type covariance.
assert contrast > 3 * max_se
print(f"late minus early: {contrast}, maximum SE={max_se}, "
      f"minimum |z|={contrast/max_se:.9f}, "
      f"maximum nominal p={p_two_sided(contrast/max_se):.10g}")
assert (contrast-D(".001")) >= 3 * (max_se+D(".001"))
