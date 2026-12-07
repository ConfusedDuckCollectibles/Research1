"""Recompute aggregate SOLARIO checks with Python 3 standard library."""
from math import exp, hypot, log, sqrt
from statistics import NormalDist
from fractions import Fraction

z = NormalDist().inv_cdf(.975)
d = 14
beta_upper = log(1.765)
info_max = d / 4
wald_lower_max = exp(beta_upper - z / sqrt(info_max))
lr_max = info_max * beta_upper**2
print(f"Cox: SE >= {1/sqrt(info_max):.6f}; 95% Wald lower <= {wald_lower_max:.6f}; LR <= {lr_max:.6f}")
assert wald_lower_max < 1 < 1.205 and lr_max < z*z

def wilson(k, n):
    p = k/n
    c = p + z*z/(2*n)
    r = z*sqrt(p*(1-p)/n + z*z/(4*n*n))
    f = 1 + z*z/n
    return (c-r)/f, (c+r)/f

for label, a, b in [('definite',26,34),('plus probable',42,43),('plus possible',45,45)]:
    dp, dq = 234, 241
    out = []
    for i in range(9):
        for j in range(4):
            p, q = Fraction(a+i,dp), Fraction(b+j,dq)
            dif = p-q
            upper = dif + hypot(wilson(a+i,dp)[1]-p,q-wilson(b+j,dq)[0])
            wald = dif + z*sqrt(p*(1-p)/dp+q*(1-q)/dq)
            out.append((dif, upper, wald))
    assert min(x[0] for x in out) == Fraction(a,dp)-Fraction(b+3,dq)
    assert max(x[0] for x in out) == Fraction(a+8,dp)-Fraction(b,dq)
    lo,hi = min(x[0] for x in out), max(x[0] for x in out)
    w,n = max(x[2] for x in out),max(x[1] for x in out)
    print(f"{label:14s} risk difference [{100*lo:.4f}, {100*hi:.4f}] pp; maximum upper limits {100*w:.4f} Wald, {100*n:.4f} Newcombe")
    assert (n < .10) == (label=='definite')
