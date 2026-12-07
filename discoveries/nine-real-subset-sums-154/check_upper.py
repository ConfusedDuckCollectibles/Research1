# Adapted from Scott Schubr, Edition 2 (CC BY 4.0); see LICENSE.txt.
"""Check the 161 construction for nine separated subset sums."""

WEIGHTS = (77, 117, 137, 148, 154, 157, 159, 160, 161)
sums = [0]
for weight in WEIGHTS:
    sums += [value + weight for value in sums]
sums.sort()
assert len(sums) == 512
minimum_gap = min(b - a for a, b in zip(sums, sums[1:]))
assert minimum_gap == 1
print(f"Upper bound {max(WEIGHTS)} verified with {len(sums)} sums and gap {minimum_gap}.")
