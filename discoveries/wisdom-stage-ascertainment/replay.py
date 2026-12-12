#!/usr/bin/env python3
"""Aggregate-only sensitivity checks for WISDOM; Python standard library."""
from itertools import product
from math import comb, exp
MR, MA = 75004, 73703

def root(f, target, lo, hi):
    assert f(lo) >= target >= f(hi)
    for _ in range(80):
        mid = (lo + hi) / 2
        if f(mid) > target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

def pois_cdf(k, lam):
    t = total = exp(-lam)
    for i in range(1, k + 1):
        t *= lam / i
        total += t
    return total

def p_lower(a, b, exposure_ratio):
    n = a + b
    p = exposure_ratio / (1 + exposure_ratio)
    return sum(comb(n, k) * p**k * (1-p)**(n-k) for k in range(a+1))

def difference(a, b):
    return 1e5*(a/MR - b/MA)

rows = [(a, b, difference(21+a, 31+b)) for a,b in product(range(13), range(10))]
print("Original complete-time crude rate difference from all stage assignments:")
lo, hi = min(d for _,_,d in rows), max(d for _,_,d in rows)
rev = [(a,b) for a,b,d in rows if d>0]
print(len(rows), lo, hi, rev)
assert rev == [(11,0), (12,0), (12,1)]
print("Maximum simultaneous one-sided 95% upper bound (two Poisson tails):")
# Monotone in risk events and inverse-monotone in annual events, so the worst
# case is all 12 unclassified cases advanced in the risk arm and none in annual.
risk_upper = root(lambda l: pois_cdf(33,l), .025, 0., 200.)
annual_lower = root(lambda l: pois_cdf(30,l), .975, 0., 200.)
hi95 = difference(risk_upper, annual_lower)
print(hi95)
assert hi95 < 50

# Inclusion-exclusion diagnostic. The tables need a shared event universe for
# this reconstruction to equal the reported composite.
union = (21+32-8, 31+25-12)
assert union == (45,44)
print("eTable 5 implied unions, eTable 4 reported unions:", union, (41,43))

# September conference abstract (24,40); November counts are from conference
# news (30,44), not the official online abstract. Compare matched sensitivities.
ratio = MR/MA
for lab,a,b in [("2025 original",21,31), ("2026 September abstract",24,40),
                ("2026 November reported",30,44)]:
    crit = root(lambda e: p_lower(a,b,e), .025, .2, 3.)
    print(lab,a,b,2*p_lower(a,b,1.),2*p_lower(a,b,ratio),crit)
