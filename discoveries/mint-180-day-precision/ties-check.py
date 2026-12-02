"""Exact arithmetic synthetic controls; no patient records or SAS executable."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import log, prod, sqrt
from random import Random
from statistics import NormalDist

def order_information(w, x, subset):
    mass = first = second = F(0)
    for seq in permutations(subset):
        remaining = list(range(len(w)))
        a, s, h = F(1), F(0), F(0)
        for j in seq:
            total = sum(w[k] for k in remaining)
            p = F(sum(w[k]*x[k] for k in remaining), total)
            a *= F(w[j], total)
            s += x[j] - p
            h += p*(1-p)
            remaining.remove(j)
        mass += a
        first += a*s
        second += a*(s*s-h)
    return (first/mass)**2 - second/mass

def discrete_information(w, x, d):
    mass = first = second = 0
    for sub in combinations(range(len(w)), d):
        a = prod(w[k] for k in sub)
        b = sum(x[k] for k in sub)
        mass += a
        first += a*b
        second += a*b*b
    return F(second,mass) - F(first,mass)**2

rng = Random(154223)
continuous = discrete = 0
for n in range(2,9):
    for d in range(1,n+1):
        for k in range(1,n):
            x = [int(i < k) for i in range(n)]
            for _ in range(8):
                w = [rng.randint(1,30) for _ in x]
                assert 0 <= discrete_information(w,x,d) <= F(d,2)
                discrete += 1
                if d <= 5:
                    assert order_information(w,x,rng.sample(range(n),d)) <= F(d,4)
                    continuous += 1
assert order_information([1,1],[0,1],[0]) == F(1,4)
assert discrete_information([1,1],[0,1],1) == F(1,4)
z = NormalDist().inv_cdf(.975)
width = log(1.115/1.045)
for c, expected in ((4,14621),(2,7311)):
    assert expected-1 < c*(2*z/width)**2 < expected
    assert 2*z*sqrt(c/4266) > width
print(f"{continuous} ordering checks; {discrete} tied-subset checks")
print(f"Maximum rounded log width {width:.8f}; minimum deaths 14621 / 7311")
