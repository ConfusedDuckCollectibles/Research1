"""Independently check rational totals and coverage, not the leaf witnesses."""
from fractions import Fraction as Q
import json,sys
data=json.load(open(sys.argv[1]))
key=lambda d:(Q(d['c']),d['cutoff'],Q(d['H']))
assert key(data)==(Q(86,25),9880,Q(25649,25000))
C=R=Q(0); end=0
for row in data['cells']:
    a,b=row['lo'],row['hi']
    assert type(a) is type(b) is int and end==a<b<=100
    assert key(row)==key(data) and row['n']>0
    c,r=Q(row['C']),Q(row['R'])
    l,u=Q(a,100),min(Q(b,100),Q(255,256))
    assert 0<=c<=u-l
    assert 0<=r<=max(Q(0),min(u,Q(2,3))-max(l,Q(23,40)))
    C+=c; R+=r; end=b
assert end==100 and C==Q(data['charge']) and R==Q(data['reserve']) and C<R
print('Total exact charge',C)
print('Total exact reserve',R)
print('Strict exact margin',R-C,'approx',float(R-C))
