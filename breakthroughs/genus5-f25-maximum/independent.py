"""Independent defect-four enumeration with integer discriminants only."""
from fractions import Fraction
from math import comb

def upper(m, j):
    return int(comb(m, j) * Fraction(4, m)**j)

# Coefficients are listed in descending powers, including the leading 1.
found = {(1, -4)}
for b in range(1, upper(2, 2) + 1):
    if 16 - 4*b >= 0:
        found.add((1, -4, b))

for b in range(1, upper(3, 2) + 1):
    for c in range(1, upper(3, 3) + 1):
        # Discriminant of x^3 - 4*x^2 + b*x - c.
        disc = 16*b*b - 4*b**3 - 256*c - 27*c*c + 72*b*c
        if disc >= 0:
            found.add((1, -4, b, -c))
# At degree four the positive integer product is <= (4/4)^4.
# Equality in AM–GM forces the four roots to be equal to 1.
found.add((1, -4, 6, -4, 1))
assert found == {
    (1,-4), (1,-4,1), (1,-4,2), (1,-4,3), (1,-4,4),
    (1,-4,4,-1), (1,-4,5,-2), (1,-4,6,-4,1),
}
# Any real roots are positive: alternating signs give no nonpositive root.
for coeffs in sorted(found, key=lambda c: (len(c), c)):
    print(coeffs)
