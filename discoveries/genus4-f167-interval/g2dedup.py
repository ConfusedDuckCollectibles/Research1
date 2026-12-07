"""Canonicalize split-infinity sextics and keep all checked high-point classes."""
from math import comb
from sympy import Poly, symbols
from pathlib import Path
from collections import Counter
p=167
x=symbols('x')
sq={i*i%p:i for i in range(1,p)}
inv=[0]+[pow(i,-1,p) for i in range(1,p)]
binom=[[comb(i,j) for j in range(i+1)] for i in range(7)]
def translate(f,t):
    u=[pow(t,i,p) for i in range(7)]
    return [sum(f[i]*binom[i][j]*u[i-j] for i in range(j,7))%p for j in range(7)]
def norm(f):
    a = translate(f,-f[5]*inv[6])
    if a[4]:
        t=1 if a[4] in sq else 5
        s=sq[a[4]*inv[t]%p]
        scales=[s,p-s]
    elif a[3]:
        scales=[pow(a[3],pow(3,-1,p-1),p)]
    else:
        scales=range(1,p)
    for s in scales:
        yield tuple(a[j]*pow(inv[s],6-j,p)%p for j in range(5))
def orbit(f):
    yield from norm(f)
    for t in range(p):
        a=translate(f,t)
        if a[0] not in sq: continue
        # x -> t+1/x, then divide polynomial by its square leading term.
        lead=inv[a[0]]
        yield from norm([(lead*v)%p for v in a[::-1]])
def main():
    groups={}
    counts=Counter()
    for a in (0,1,5):
        for line in Path(f'g2-{a}.log').read_text().splitlines():
            h=tuple(map(int,line.split()))
            if 215<=h[-1]<=218:
                f=h[-2::-1]
                groups[f]=h[-1]
                counts[h[-1]]+=1
    assert sum(counts.values())==len(groups),counts
    while groups:
        f=min(groups)
        N=groups[f]
        pol=Poly.from_list([1,0,*f[::-1]],x,modulus=p)
        if pol.gcd(pol.diff()).degree()!=0:
            del groups[f]
            continue
        orb=set(orbit((*f,0,1)))
        assert f in orb
        assert all(groups.get(u)==N for u in orb), (f,N,len(orb))
        for u in orb: del groups[u]
        print(*f,0,1,N)
if __name__=='__main__':main()
