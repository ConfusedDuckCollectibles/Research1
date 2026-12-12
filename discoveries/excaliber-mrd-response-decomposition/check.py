"""Aggregate EXCALIBER-RRMM response check; no individual data."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as F
from math import comb, sqrt
from itertools import product

N=400

def from_display(pct):
    out=[k for k in range(N+1) if (D(100*k)/D(N)).quantize(D('.1'),rounding=ROUND_HALF_UP)==D(pct)]
    assert len(out)==1
    return out[0]

def wilson(x,n,z=1.959963984540054):
    a=z*z/n; p=x/n
    r=z*sqrt(p*(1-p)/n+a/(4*n))
    return ((p+a/2-r)/(1+a),(p+a/2+r)/(1+a))

def newcombe(a,n,b,m):
    p,q=a/n,b/m
    la,ua=wilson(a,n); lb,ub=wilson(b,m)
    return p-q-sqrt((p-la)**2+(ub-q)**2), p-q+sqrt((ua-p)**2+(q-lb)**2)

def fisher_p(a,n,b,m):
    k=a+b
    # Given the positive count k, the two row totals fix the hypergeometric law.
    obs=comb(n,a)*comb(m,b)
    return F(sum(z for x in range(max(0,k-m),min(k,n)+1)
                 if (z:=comb(n,x)*comb(m,k-x)) <= obs),comb(n+m,k))

def pp(x):return f'{float(100*x):.4f}'

def bound_spans(c1,c0,m1,m0,cap):
    candidates=[]
    for d in range(cap+1):
        t=c0-d
        if t<=0:continue
        r1=(max(0,m1-c1+t),min(t,m1))
        r0=(max(0,m0-d),min(t,m0))
        candidates.append((F(r1[0]-r0[1],t),F(r1[1]-r0[0],t)))
    return min(x for x,y in candidates),max(y for x,y in candidates)

def exhaustive(c1,c0,m1,m0,cap):
    out=set()
    for t in range(max(1,c0-cap),c0+1):
        for a,b in product(range(t+1), repeat=2):
            if 0<=m1-a<=c1-t and 0<=m0-b<=c0-t:
                out.add(F(a-b,t))
    return min(out),max(out)

m1,m0=[from_display(s) for s in ('40.3','23.5')]
c1,c0=[from_display(s) for s in ('45.8','26.8')]
assert (c1,c0,m1,m0)==(183,107,161,94)
p1,p0=F(c1,N),F(c0,N); q1,q0=F(m1,c1),F(m0,c0)
A=(p1-p0)*(q1+q0)/2
B=(q1-q0)*(p1+p0)/2
assert A+B==F(m1-m0,N)
print('Raw:', c1,c0,m1,m0)
print('MRD-negative CR difference (pp)',pp(A+B))
print('Symmetric contributions (pp)',pp(A),pp(B),'share of CR component',pp(A/(A+B)))
print('Conditional percentages and difference:',*[pp(x) for x in (q1,q0,q1-q0)])
print('Illustrative nominal 95% CI of conditional difference:',*[pp(x) for x in newcombe(m1,c1,m0,c0)])
print('Descriptive Fisher exact p:',float(fisher_p(m1,c1,m0,c0)))
for cap in (0,10,20):
    z=bound_spans(c1,c0,m1,m0,cap)
    assert z==exhaustive(c1,c0,m1,m0,cap)
    print('Always-CR bound, lost-CR cap (pp)',pp(F(cap,N)),*[pp(x) for x in z])
