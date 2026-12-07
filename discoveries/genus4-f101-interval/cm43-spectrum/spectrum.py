from collections import defaultdict
from math import isqrt, prod, comb
from fractions import Fraction
from itertools import product
from pathlib import Path
from sympy import factorint,isprime,legendre_symbol, Poly, symbols
from period import hmat, W
def read(n):
    u={int(i):(int(a),int(b)) for i,a,b,*_ in
            (s.split() for s in Path(f'all{n}.txt').read_text().splitlines())}
    assert set(u)==set(range(1,70))
    return u
data=read(1)
assert data==read(2)
zeros={i for i,(a,b) in data.items() if not a and not b}
assert zeros=={13,33,41,62,63,64,65,66,67,68,69}
# Every zero class decomposes already before reduction.
split={13:{0,2},33:{0,2},41:{0,3},**{k:{0} for k in range(62,70)}}
for k,H in hmat():
    if k in zeros:
        assert all(H[i,j]==0 for i in split[k] for j in set(range(4))-split[k])
# Totally positive algebraic integers of degree <=4 and trace degree + 1.
# Maclaurin bounds each coefficient; Sturm counts roots with no rounding.
x=symbols('x')
for d in (2,3,4):
    t=d+1
    ranges=[range(1,int(Fraction(t,d)**k*comb(d,k))+1) for k in range(2,d+1)]
    found=[]
    for es in product(*ranges):
        a=[1,-t]+[(-1)**k*v for k,v in enumerate(es,2)]
        poly=Poly.from_list(a,x)
        if poly.is_irreducible and poly.count_roots(0,t)==d:found.append(a)
    assert found==([[1,-3,1]] if d==2 else [])
print('Verified defect-one positive factor classification.')
geom=defaultdict(list)
Norm={}
allfactors=set()
for i,(a,b) in data.items():
    if i in zeros:continue
    n=a*a+a*b+11*b*b
    factors=factorint(n)
    assert prod(p**k for p,k in factors.items())==n and all(p<2**64 and isprime(p) for p in factors)
    Norm[i]=(n,factors)
    for p in factors:
        if p<=7 or p==43 or legendre_symbol(-43,p)!=1:continue
        # Roots of w²-w+11 mod p; ask for one square root of -43 rather
        # than scanning residues when p is large.
        from sympy import sqrt_mod
        roots=sorted({(1+x)*pow(2,-1,int(p))%p for x in sqrt_mod(-43,p,all_roots=True)})
        assert len(roots)==2
        vanish=[int(r) for r in roots if (a+b*r)%p==0]
        assert vanish
        geom[int(p)].append((i,vanish))
        allfactors.add(int(p))
print('Exact characteristic-zero zeros:',*sorted(zeros))
print('Ordinary split primes:',len(geom))
for p,t in sorted(geom.items()):
    print(p, ' '.join(f'{i}@'+','.join(map(str,roots)) for i,roots in t))
examples=[]
for m in range(23,2001,2):
    p=(m*m+43)//4
    if p<=10**6 and isprime(p) and isqrt(4*p)==m:examples.append((p,m))
main=[(p,m,p+4*m-1) for p,m in examples if p not in geom]
exceptions=[(p,m) for p,m in examples if p in geom]
print('Primes p<=1e6 with simple ordinary maximal-trace discriminant -43:',len(examples))
print('Defect-zero excluded:',len(main),'; not excluded by this check:',exceptions)
print('Smallest resulting (p,m,upper):',main[:18])
Path("bounds.csv").write_text("p,m,upper_bound\n"+"".join(",".join(map(str,row))+"\n" for row in main))
print('Worst factor bit length:',max(p.bit_length() for p in allfactors))
print('F101 vanishes at indecomposable polarization:',101 in geom)
