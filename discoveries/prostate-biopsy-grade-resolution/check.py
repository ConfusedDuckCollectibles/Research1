#!/usr/bin/env python3
"""Aggregate-only replay: no patient-level data or packages."""
from fractions import Fraction as F
from itertools import product

def diff(x, y, n, m):
    return F(x, n)-F(y, m)

# TRANSLATE randomized denominators and available biopsies. Outcomes
# as recorded in the main paper, with no imputation of the 39 missing.
a, b, ma, mb = 562, 564, 15, 24
g2a, g2b = 329-123, 294-129
g3a, g3b = 123, 129

def completion(n):
    return [(j,k) for j in range(n+1) for k in range(n-j+1)]

def outcomes(i,j,k,l):
    d2 = diff(g2a+i,g2b+k,a,b)
    d3 = diff(g3a+j,g3b+l,a,b)
    return (d2,d3,d2+d3,d2-d3)

v = list(outcomes(i,j,k,l) for (i,j),(k,l) in product(completion(ma),completion(mb)))
p = outcomes(0,0,0,0)
# Cross-check exhaustive enumeration with each analytic corner.
lo = (p[0]-F(mb,b), p[1]-F(mb,b), p[2]-F(mb,b), p[3]-F(ma,a)-F(mb,b))
hi = (p[0]+F(ma,a), p[1]+F(ma,a), p[2]+F(ma,a), p[3]+F(ma,a)+F(mb,b))
for name,x,y,z,vv in zip(('GG2','GG3+','GG2+','GG2 minus GG3+'),p,lo,hi,zip(*v)):
    assert (min(vv),max(vv))==(y,z)
    print(f'TRANSLATE {name:15s}: {100*float(x):+.4f} pp; completions [{100*float(y):+.4f}, {100*float(z):+.4f}]')
assert lo[0]>0 and lo[2]>0 and lo[3]>0 and lo[1]<0<hi[1]

# PREVENT-2 observed grade margins; randomization arm sizes are not
# taken from a guess. Let all 79 omitted participants have any split.
a,b=486,475
tp=(143,132,211)
tr=(128,176,171)
assert sum(tp)==a and sum(tr)==b
for label,x,y in zip(('negative','GG1','GG2+','any cancer'),(*tp,343),(*tr,347)):
    low = min(diff(x,y+79-m,a+m,b+79-m) for m in range(80))
    high = max(diff(x+m,y,a+m,b+79-m) for m in range(80))
    print(f'PREVENT-2 {label:11s}: {100*float(diff(x,y,a,b)):+.4f} pp; completions [{100*float(low):+.4f}, {100*float(high):+.4f}]')

# Point-margin feasibility if the two study-indication subgroups
# have identical three-category probability vectors across methods.
feasible=[]
for ta in range(277,487):
    u,v=F(ta,a),F(752-ta,b)
    if u==v:
        continue
    p,q=[F(t,a) for t in tp],[F(t,b) for t in tr]
    A = [((1-v)*x-(1-u)*y)/(u-v) for x,y in zip(p,q)]
    B = [(u*y-v*x)/(u-v) for x,y in zip(p,q)]
    if min(A+B)>=0 and max(A+B)<=1:
        assert sum(A)==sum(B)==1
        assert [u*x+(1-u)*y for x,y in zip(A,B)]==p
        assert [v*x+(1-v)*y for x,y in zip(A,B)]==q
        feasible.append((u-v,ta))
min_pos=min(x for x in feasible if x[0]>0)
max_neg=max(x for x in feasible if x[0]<0)
assert (min_pos[1],max_neg[1])==(416,322)
print('Minimum prevalence imbalances reproducing PREVENT-2 margins by mix alone:',
      100*float(min_pos[0]),100*float(max_neg[0]),'pp')
