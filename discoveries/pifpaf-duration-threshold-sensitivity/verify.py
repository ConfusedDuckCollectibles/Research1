"""Dense independent parameterization of the rounded log-Wald intervals."""
from math import log, erfc, sqrt
from statistics import NormalDist
import contextlib
import io
with contextlib.redirect_stdout(io.StringIO()):
    from sensitivity import DATA, bounds

z=NormalDist().inv_cdf(.975)
for k,(r,l,u) in DATA.items():
    l1,l2=log(l-.005),log(l+.005)
    u1,u2=log(u-.005),log(u+.005)
    a,b=log(r-.005),log(r+.005)
    lo=1.; hi=0.
    for i in range(100001):
        x=a+(b-a)*i/100000
        s0=max((x-l2)/z,(u1-x)/z)
        s1=min((x-l1)/z,(u2-x)/z)
        if not 0<s0<=s1: continue
        lo=min(lo,erfc(abs(x)/(sqrt(2)*s0)))
        hi=max(hi,erfc(abs(x)/(sqrt(2)*s1)))
    exact_lo,exact_hi=bounds(r,l,u)
    assert -1e-12<=lo-exact_lo<.000001 and -1e-12<=exact_hi-hi<.000001,(k,lo,hi)
print("Independent log-estimate grid agrees with every endpoint extremum within 0.000001.")
