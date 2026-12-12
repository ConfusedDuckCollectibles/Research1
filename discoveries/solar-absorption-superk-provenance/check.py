"""Contrast a future background rejection threshold and an observed limit."""
from math import exp, fsum, lgamma, log, factorial

def cdf(n, mean):
    if mean == 0:
        return 1.0
    return fsum(exp(k*log(mean)-mean-lgamma(k+1)) for k in range(n+1))

def cdf_direct(n, mean):
    return exp(-mean) * fsum(mean**k/factorial(k) for k in range(n+1))

def disc(b):
    k = 1
    while 1-cdf(k-1,b) > .1:
        k += 1
    return k

def limit(n,b):
    lo, hi = 0., 1000.
    for _ in range(80):
        m = (lo+hi)/2
        if cdf(n,m+b) > .1:
            lo = m
        else:
            hi = m
    return hi

for n,b,k in [(0,0,1),(1,1,3),(10,10,15),(100,100,114)]:
    assert disc(b)==k
    s=limit(n,b)
    assert abs(cdf_direct(n,b+s)-.1) < 1e-12
    print(f"b={b:3}, n_obs={n:3}: background-rejection total count {k:3}, "
          f"observed upper limit {s:.6f} signal events")
assert abs(limit(0,0)-log(10)) < 1e-12
