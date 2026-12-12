"""Audit computations for the public Can-Prevent-Lung protocol (Python 3 only)."""
from fractions import Fraction as F
from math import comb
from itertools import product

def tail(n,k,p):
    return sum((comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1)),F(0))

def mass_fn(n,p):
    m=[F(1)]
    for _ in range(n):
        a=[F(0)]*(len(m)+1)
        for j,x in enumerate(m):
            a[j]+=(1-p)*x
            a[j+1]+=p*x
        m=a
    assert sum(m)==1
    return m

for n in (35,40):
    null=F(65,100)
    threshold=next(k for k in range(n+1) if tail(n,k,null)<=F(5,100))
    assert threshold==(28 if n==35 else 32)
    print(f"n={n}; critical count={threshold}; rate={threshold/n:.3%}")
    for rate in (65,70,75,80,85):
        p=F(rate,100); t=tail(n,threshold,p)
        assert t==sum(mass_fn(n,p)[threshold:])
        print(f"  reference {rate}%: pass probability {float(t):.4%}")

print("With 35 observed outcomes out of 40:")
for good in range(27,33):
    x=[m for m in range(6) if (good+m)>=32]
    assert set(x)=={sum(a) for a in product((0,1),repeat=5) if good+sum(a)>=32}
    print(f"  observed successes={good}; minimum successes among 5 missing: {min(x) if x else 'impossible'}")

# Idealized volume calculation: common constant pi/6 cancels for spheres.
print("Diameter cutoffs under equal scaling:")
print(f"  +20% diameter => +{(1.2**3-1)*100:.4f}% volume")
print(f"  +20% volume => +{(1.2**(1/3)-1)*100:.4f}% diameter")
base=(3,15)
for followup in ((7,15),(3,16)):
    inc_d=F(sum(followup),sum(base))-1
    inc_v=F(sum(d**3 for d in followup),sum(d**3 for d in base))-1
    assert (inc_d>=F(1,5))!=(inc_v>=F(1,5))
    print(f"  {base}->{followup} mm: sum-diameter growth {float(inc_d):.4%}; sum-volume growth {float(inc_v):.4%}")
