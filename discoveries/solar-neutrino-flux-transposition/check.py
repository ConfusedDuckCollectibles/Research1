"""Check the solar flux input transposition; not a stellar-model refit."""
from fractions import Fraction as Q

# Same numerical convention as the displayed rows. Use the source's upper
# pp uncertainty where a symmetric source comparison is requested.
rows = (
    ("pp", Q("5.2"), Q(".1"), Q("5.941"), Q(".024"), Q(".01")),
    ("B8", Q("5.941"), Q(".024"), Q("5.2"), Q(".1"), Q(".02")),
)
assert rows[0][1:3] == rows[1][3:5]
assert rows[1][1:3] == rows[0][3:5]

contrib = Q(0)
for name, measured, sigma, cited, cited_sigma, future in rows:
    shift = (measured / cited - 1) * 100
    pull = (cited - measured) / sigma
    contrib += pull**2
    print(f"{name}: center shift {float(shift):+.4f}%, "
          f"printed uncertainty {100*float(sigma/measured):.4f}%, "
          f"cited uncertainty {100*float(cited_sigma/cited):.4f}%, "
          f"future {100*float(future):.2f}%")

assert contrib == Q("1008.173725")
_, a, b, c, d, f = rows[1]
assert b/a < f and d/c < f
print(f"Two-term objective contribution at cited centers: {float(contrib):.6f}")
