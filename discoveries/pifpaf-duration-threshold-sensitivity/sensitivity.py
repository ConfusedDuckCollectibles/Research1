"""Sensitivity checks using only the trial's public rounded aggregate estimates."""
from math import erfc, log, sqrt
from statistics import NormalDist
from fractions import Fraction

Z=NormalDist().inv_cdf(.975)
DATA={
    "30 s": (.75,.51,1.09),
    "1 h": (.64,.41,.99),
    "6 h": (.62,.38,1.03),
    "1 d": (.37,.18,.78),
    "2 d": (.40,.18,.88),
    "7 d": (.51,.22,1.23),
}

def bounds(r, l, u):
    """All rounding-compatible Wald parameters (log RR, log CI endpoints)."""
    d=.005
    a,b=log(l-d),log(l+d)
    c,e=log(u-d),log(u+d)
    lo,hi=2*log(r-d),2*log(r+d)
    # Intersection of l and u boxes with allowed l+u; no optimizing over
    # a grid. The z-score is linear-fractional with positive denominator.
    pts=[(x,y) for x in (a,b) for y in (c,e)]
    pts.extend((x,s-x) for x in (a,b) for s in (lo,hi))
    pts.extend((s-y,y) for y in (c,e) for s in (lo,hi))
    za=[]
    for x,y in pts:
        tol=1e-12
        if a-tol<=x<=b+tol and c-tol<=y<=e+tol and lo-tol<=x+y<=hi+tol:
            za.append(-Z*(x+y)/(y-x))
    assert za
    return tuple(erfc(z/sqrt(2)) for z in (max(za),min(za)))

def holm(ps):
    ordered=sorted(ps,key=ps.get)
    out={}
    q=0
    for i,k in enumerate(ordered):
        q=max(q,min(1,(len(ps)-i)*ps[k]))
        out[k]=q
    return out

p={}
for name,(r,l,u) in DATA.items():
    lo,hi=bounds(r,l,u)
    p[name]=(lo,hi)
    print(f"{name}: compatible Wald P [{lo:.6f}, {hi:.6f}]")
for extra in (False,True):
    keys=[k for k in p if k!="30 s"]
    if extra:
        keys+=["burden"]
        p["burden"]=(.035,.045) # rounding envelope for reported P=.04
    h=[holm({k:p[k][side] for k in keys}) for side in (0,1)]
    print(f"Holm with {len(keys)} outcomes:")
    for k in keys: print(f" {k} [{h[0][k]:.6f}, {h[1][k]:.6f}]")
print("Nominal 29-test Bonferroni cutoff",f"{.05/29:.6f}")

# Coarse contrast of 1-day and primary log-rate ratios. Neither the joint
# covariance nor time-to-event data are published in the abstract.
rho={}
for k,(m,l,u) in DATA.items():
    if k in ("30 s","1 d"):
        rho[k]=log(m),(log(u)-log(l))/(2*Z)
a,sa=rho["30 s"];b,sb=rho["1 d"]
cut=(sa*sa+sb*sb-((a-b)/Z)**2)/(2*sa*sb)
print(f"Approximate required correlation for 1-day vs 30-second log-RR contrast: {cut:.6f}")
for corr in (0,.25,.5,.75):
    s=sqrt(sa*sa+sb*sb-2*corr*sa*sb)
    print(f" rho {corr:.2f}: contrast P {erfc(abs(a-b)/(s*sqrt(2))):.6f}")

# Strictly narrower episode definition: among counted patients, remove
# people whose only qualifying episodes fail the stricter definition.
# This is a hypothetical count comparison, not the trial's survival model.
tied_or_reversed=[]
for a in range(52):
    for b in range(64):
        d=Fraction(51-a,102)-Fraction(63-b,104)
        if d>=0: tied_or_reversed.append((a,b,d))
for a in (0,1,5):
    b=next(b for i,b,d in tied_or_reversed if i==a)
    print(f"only-short removed: with {a} add-on patients, at least {b} control patients erase crude direction")
