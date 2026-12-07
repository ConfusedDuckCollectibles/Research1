"""Closed-form replay independent of the count enumeration."""
from fractions import Fraction as Q
def bounds(S,E,D0,D1):
    return ((Q(max(0,E-D0),S),Q(min(S,E),S)),
            (Q(max(0,E-D0-D1),S),Q(min(S,E),S)))
T=bounds(64,25,6,9)
C=bounds(105,38,6,20)
for (lo,hi),(a,b) in zip(T,C):
    print(lo-b,hi-a, '=>', *(round(100*float(v),4) for v in (lo-b,hi-a)))
assert T==((Q(19,64),Q(25,64)),(Q(10,64),Q(25,64)))
assert C==((Q(32,105),Q(38,105)),(Q(12,105),Q(38,105)))
assert T[0][0]-C[0][1]<0<T[0][1]-C[0][0]
