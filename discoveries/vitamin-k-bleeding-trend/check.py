#!/usr/bin/env python3
"""Two exact endpoint decompositions; only publicly reported aggregate inputs."""
from fractions import Fraction as F
from itertools import product
from math import ceil,floor

P=(F('0.031'),F('0.068'))      # fraction with no recorded IM vitamin K
A=(F('225.3'),F('394.0'))      # diagnosed bleed rate per 10,000, unrecorded
B=(F('136.6'),F('221.8'))      # diagnosed bleed rate per 10,000, recorded
N=(250111+259779,296980+307316)  # Supplement eTable 3, female + male
HP=F(1,2000)                   # ±0.05 percentage points
HR=F(1,20)                     # ±0.05 per 10,000

def mix(p,a,b):
    return p*a+(1-p)*b

def amounts(p0,p1,a0,a1,b0,b1):
    m0,m1=mix(p0,a0,b0),mix(p1,a1,b1)
    cross0,cross1=mix(p1,a0,b0),mix(p0,a1,b1)
    delta=m1-m0
    assert delta>0
    c0,c1=cross0-m0,m1-cross1
    assert c0==(p1-p0)*(a0-b0) and c1==(p1-p0)*(a1-b1)
    p=(p0+p1)/2
    w0,w1=(1-p)*(b1-b0),p*(a1-a0)
    assert delta==(c0+c1)/2+w0+w1
    return m0,m1,delta,c0,c1,(c0+c1)/2,w0,w1

x=amounts(*P,*A,*B)
for s,v in zip(('2017 overall','2025 overall','rise','mix at 2017 rates','mix at 2025 rates','symmetric mix',
                'within recorded K','within no recorded K'),x):
    print(s, f'{float(v):.6f}')
for n in (3,4,5,6,7):
    print('share',n,f'{float(100*x[n]/x[2]):.6f}%')

z=[]
for v in product(*(tuple(q+t for t in (-h,h)) for q,h in zip((*P,*A,*B),(HP,HP,HR,HR,HR,HR)))):
    a=amounts(*v)
    z.append([100*a[j]/a[2] for j in (3,4,5)])
round_lo=[min(t[j] for t in z) for j in range(3)]
round_hi=[max(t[j] for t in z) for j in range(3)]
for j in range(3):
    print('continuous rounding box',j,f'{float(round_lo[j]):.6f}% to {float(round_hi[j]):.6f}%')
assert max(round_hi)<7

def counts(start,end):
    # Closed rounding intervals include ties to be conservative.
    return range(ceil(start),floor(end)+1)

def cells(i):
    n=N[i]
    for na in counts((P[i]-HP)*n,(P[i]+HP)*n):
        nb=n-na
        for ea in counts((A[i]-HR)*na/10000,(A[i]+HR)*na/10000):
            for eb in counts((B[i]-HR)*nb/10000,(B[i]+HR)*nb/10000):
                yield F(na,n),F(ea*10000,na),F(eb*10000,nb)

s0,s1=[list(cells(i)) for i in range(2)]
print('compatible whole-count endpoint tables',len(s0),len(s1))
imin=[F(100)]*3; imax=[F(0)]*3
# Integer-constrained independent replay of each admissible pair of cohort tables.
# Evaluate every candidate with exact fractions.
for p0,a0,b0 in s0:
    for p1,a1,b1 in s1:
        dp=p1-p0; da=a0-b0; db=a1-b1
        total=mix(p1,a1,b1)-mix(p0,a0,b0)
        val=tuple(100*dp*dd/total for dd in (da,db,(da+db)/2))
        imin=[min(a,b) for a,b in zip(imin,val)]
        imax=[max(a,b) for a,b in zip(imax,val)]
for j in range(3):
    assert round_lo[j]<=imin[j]<=imax[j]<=round_hi[j]
    print('whole-count constraint',j,f'{float(imin[j]):.6f}% to {float(imax[j]):.6f}%')

# Pooled Table 2 timing cross-check, irrelevant to the annual decomposition.
for n,all_bleeds,birth,after in ((234825,6762,6589,241),(5005955,93066,91106,2410)):
    assert 0<=birth+after-all_bleeds<=min(birth,after)
    assert all_bleeds-birth>=0
    print('pooled cohort',n,'postdischarge-only',all_bleeds-birth,'both windows',birth+after-all_bleeds)
# All infants with an in-hospital bleeding code are already included in the
# six-month total, even if they also had a later code. The residual is
# postdischarge-only. Allocate every such pooled record to 2025 to upper-bound
# the positive change in the postdischarge-only component.
late_pool = (6762-6589)+(93066-91106)
late_delta_max = F(10000*late_pool,N[1])
# Exact min of change in total annual rate; for this bound inter-year pairs
# are separable (minimum 2025 minus maximum 2017).
min_rise=min(mix(*y) for y in s1)-max(mix(*y) for y in s0)
assert min_rise>late_delta_max
birth_share_min=100*(1-late_delta_max/min_rise)
assert birth_share_min>62
print('pooled postdischarge-only infants',late_pool)
print('largest possible postdischarge-only contribution per 10,000',f'{float(late_delta_max):.6f}')
print('lowest possible observed rise per 10,000',f'{float(min_rise):.6f}')
print('birth-stay-coded contribution lower bound',f'{float(birth_share_min):.6f}%')
