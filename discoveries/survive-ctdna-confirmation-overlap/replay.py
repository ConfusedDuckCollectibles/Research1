"""Sharp aggregate-data identification bounds for SABCS 2026 SURVIVE P5-7-26."""
from itertools import product
from math import comb
from fractions import Fraction

# Breast cancer subtype: counts by sole ctDNA, sole CTC, sole serum, multiple,
# then confirmed M1 at first positive and after consecutive positives.
ROWS = [
    ("HR+/HER2-", (14, 3, 10, 3), 6, 7),
    ("HER2+",     ( 6, 3,  2, 0), 6, 0),
    ("TNBC",      ( 6, 0,  3, 6), 5, 4),
]

def enumerate_row(caps, immediate, later):
    lo = hi = None
    a0 = set()
    b0 = set()
    over = set()
    for a in product(*(range(c + 1) for c in caps)):
        if sum(a) != immediate:
            continue
        for b in product(*(range(c - v + 1) for c, v in zip(caps, a))):
            if sum(b) != later:
                continue
            z = a[0] + b[0]
            rec = (z, a, b)
            if lo is None or rec < lo:
                lo = rec
            if hi is None or rec > hi:
                hi = rec
            a0.add(a[0])
            b0.add(b[0])
            over.add(z)
    assert lo is not None
    m = immediate + later
    assert (lo[0], hi[0]) == (max(0, m - sum(caps[1:])), min(m, caps[0]))
    return lo, hi, sorted(a0), sorted(b0), over

def summarize(rows, verbose=False):
    lo, hi = 0, 0
    support = {0}
    for label, p, i, j in rows:
        a, b, s, t, u = enumerate_row(p, i, j)
        if verbose:
            print(label, "total bounds", (a[0], b[0]), "min/max allocations", a[1:], b[1:])
            print("  immediate", (s[0], s[-1]), "consecutive", (t[0], t[-1]))
        lo += a[0]
        hi += b[0]
        support = {x + y for x in support for y in u}
    assert support == set(range(lo, hi + 1))
    return lo, hi

def fisher_exact_counts(a, b, n_a, n_b):
    # Two-sided conditional test orders tables by exact hypergeometric mass.
    m, n = a + b, n_a + n_b
    masses = [comb(n_a, k) * comb(n_b, m-k)
              for k in range(max(0, m-n_b), min(m, n_a)+1)]
    observed = comb(n_a, a) * comb(n_b, b)
    return Fraction(sum(v for v in masses if v <= observed), comb(n, m))

if __name__ == "__main__":
    assert summarize(ROWS, True) == (1, 25)
    print("Overall from subtype rows:", summarize(ROWS))
    print("Overall without subtype rows:", summarize([("pooled", (26,6,15,9), 17, 11)]))
    reb = set()
    for k, (n, p, a, b) in enumerate(ROWS):
        for i, j in [(1,0),(0,1)]:
            if a < i or b < j:
                continue
            t = ROWS.copy()
            t[k] = (n, p, a-i, b-j)
            reb.add(summarize(t))
    assert min(x[0] for x in reb)==0 and max(x[1] for x in reb)==25
    print("Sensitivity if a single confirmation is removed:", sorted(reb), "envelope (0,25)")
    print("Detected-diagnosis contrast, percentage points:", 100*(28/1564-16/1563))
    print("Two-sided Fisher P (descriptive only):", float(fisher_exact_counts(28,16,1564,1563)))
