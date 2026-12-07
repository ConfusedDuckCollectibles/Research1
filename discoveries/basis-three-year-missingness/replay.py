#!/usr/bin/env python3
"""Pure Python; all decisions use exact arithmetic. See README for sources."""
from fractions import Fraction as Q
from itertools import product
from math import comb, ceil

def fisher(x, y, n, m):
    k = x+y
    mass = [comb(n,i)*comb(m,k-i)
            for i in range(max(0,k-m),min(n,k)+1)]
    observed = comb(n,x)*comb(m,y)
    total = comb(n+m,k)
    assert sum(mass) == total
    return Q(sum(w for w in mass if w <= observed), total)

def analyse(x,y,n,m):
    return [(a,b,Q(x+a,n)-Q(y+b,m),fisher(x+a,y+b,n,m))
            for a,b in product(range(16),range(12))]

def delta(i,j,n,m,a,b):
    # Independent integer cross-product sign calculation.
    return (i+a)*m-(j+b)*n

def pct(x):
    return f"{100*float(x):+.5f}"

cases = {
    'territory stroke / death': (11,31,249,252),
    'stroke / MI / vascular death': (13,32,249,252),
    'landmark territory stroke / death': (3,8,241,229),
}
for name,(x,y,n,m) in cases.items():
    rows=analyse(x,y,n,m)
    lo,hi=min(r[2] for r in rows),max(r[2] for r in rows)
    no_ctrl = [r for r in rows if r[1] == 0]
    tip=min((a for a,b,d,p in no_ctrl if p >= Q(1,20)), default=None)
    revert=sum(d>=0 for a,b,d,p in rows)
    assert revert == sum(delta(x,y,n,m,a,b)>=0
                         for a,b in product(range(16),range(12)))
    count_tip=ceil(Q(y*n,m)-x)
    print(name)
    print(f"  raw difference {pct(rows[0][2])} pp; extreme completions [{pct(lo)}, {pct(hi)}] pp")
    print(f"  nonnegative completions {revert}/{len(rows)}")
    print(f"  first treatment-only additional count for nonnegative difference: {count_tip}")
    print(f"  first treatment-only additional count for Fisher p >= .05: {tip}")
    print(f"  Fisher p at report, then maximum treatment-minus-control risk completion: {float(rows[0][3]):.8f}, {float(no_ctrl[-1][3]):.8f}")

# Split-tie mRS rank statistic, lower rounding edge and conservative
# completer counts. q=F/(1+F) with F the odds.
total = 249*252
observed = (249-15)*(252-11)
qmin=Q(1375,1000)/Q(2375,1000)
qmax=Q(1385,1000)/Q(2385,1000)
# Each pair takes 0, 1/2 or 1 point, hence doubled scores are integers.
lo=ceil(2*observed*qmin)
hi=ceil(2*observed*qmax)-1+2*(total-observed)
assert lo>total
assert observed and Q(observed,total)>1/(2*qmin)
print("conditional mRS normalized rank score (no distribution assumption)")
print(f"  broad bounds, if <=15 and <=11 missing: {float(Q(lo,2*total)):.8f} to {float(Q(hi,2*total)):.8f}")
print(f"  least required observed-pair fraction before rounding: {float(1/(2*qmin)):.8f}")
