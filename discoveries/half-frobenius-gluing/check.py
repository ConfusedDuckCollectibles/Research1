"""Exact checks of all positive-root candidates with square-divisible constant."""
from fractions import Fraction
from itertools import product
from math import comb, isqrt
from sympy import Poly, symbols
x=symbols("x")

EXPECTED={
  4:{(1,-4),(1,-4,4)},
  5:{(1,-5,4),(1,-5,8,-4)},
  6:{(1,-6,4),(1,-6,8),(1,-6,9),(1,-6,9,-4),(1,-6,10,-4),
     (1,-6,12,-8),(1,-6,13,-12,4)},
  7:{(1,-7,4),(1,-7,8),(1,-7,9),(1,-7,12),(1,-7,10,-4),
     (1,-7,11,-4),(1,-7,12,-4),(1,-7,13,-4),(1,-7,14,-8),
     (1,-7,15,-9),(1,-7,16,-12),(1,-7,15,-13,4),(1,-7,16,-14,4),
     (1,-7,17,-16,4),(1,-7,18,-20,8),(1,-7,19,-25,16,-4)}
}
def square_divisor(n):
    return any(n%(a*a)==0 for a in range(2,isqrt(n)+1))

def candidates(s):
    # At d=s, AM–GM forces all roots to be 1, giving unit constant.
    for d in range(1,s):
        caps=[int(comb(d,j)*Fraction(s,d)**j) for j in range(2,d+1)]
        if d==1:
            if square_divisor(s): yield (1,-s)
            continue
        for last in range(1,caps[-1]+1):
            if not square_divisor(last): continue
            for lead in product(*(range(1,b+1) for b in caps[:-1])):
                yield (1,-s,*((-1)**j*c for j,c in enumerate((*lead,last),2)))

def sturm(a,s):
    p=Poly.from_list(a,x)
    return sum(e*q.count_roots(0,s) for q,e in p.sqf_list()[1])==p.degree()

def hermite(a):
    d=len(a)-1
    power=[d]
    for k in range(1,2*d-1):
        u=-sum(a[j]*power[k-j] for j in range(1,min(k-1,d)+1))
        power.append(u-k*a[k] if k<=d else u)
    M=[[power[i+j] for j in range(d)] for i in range(d)]
    # Exact PSD by Schur complements; scale by each strictly positive pivot.
    for i in range(d):
        p=M[i][i]
        if p<0 or (not p and any(M[i][i+1:])): return False
        if not p: continue
        for j in range(i+1,d):
            for k in range(j,d):
                M[j][k]=M[k][j]=p*M[j][k]-M[i][j]*M[i][k]
    return True

for s,expected in EXPECTED.items():
    pool=list(candidates(s))
    first={a for a in pool if hermite(a)}
    second={a for a in pool if sturm(a,s)}
    assert first==second==expected, (s,first-expected,expected-first,second-first,first-second)
    print(f"Defect {s}: both tests retained {len(first)} of {len(pool)} square-divisible candidates",flush=True)
    for a in sorted(first,key=lambda a:(len(a),a)): print(a,flush=True)
