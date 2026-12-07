"""Exact witnesses and reduction checks for N_193(4) N_283(4), and N_563(4)."""
from pathlib import Path
from sympy import Poly, symbols, isprime
from itertools import product
from fractions import Fraction
from math import comb, isqrt

def entries(path):
    return {int(i):(int(a),int(b)) for i,a,b,*_ in
            (line.split() for line in path.read_text().splitlines())}
one,two=map(lambda n:entries(Path(n)),('all1.txt','all2.txt'))
assert one==two and sorted(one)==list(range(1,70))
zeros={i for i,ab in one.items() if ab==(0,0)}
assert zeros=={13,33,41,62,63,64,65,66,67,68,69}
x=symbols('x')
# Defect-one enumeration is uniform for all three fields.
for d in (2,3,4):
    t=d+1
    found=[]
    for es in product(*(range(1,int(Fraction(t,d)**k*comb(d,k))+1) for k in range(2,d+1))):
        poly=Poly.from_list([1,-t]+[(-1)**k*v for k,v in enumerate(es,2)],x)
        if poly.is_irreducible and poly.count_roots(0,t)==d:
            found.append(poly.as_expr())
    assert found==([x*x-3*x+1] if d==2 else [])
for h in (x-2,x*x-3*x+1):
    assert abs(h.subs(x,1))==1
print('Defect one: both distinct positive-root factors have resultant one.')
def run(p,a,b,A,B,k,t,N):
    assert isprime(p)
    m=isqrt(4*p)
    assert 4*p-m*m==43 and N==p+4*m-1
    roots=[i for i in range(p) if (i*i-i+11)%p==0]
    assert len(roots)==2
    assert all((a+b*r)%p for i,(a,b) in one.items() if i not in zeros for r in roots)
    f=Poly(x**3+a*x+b,x,modulus=p)
    g=Poly((k*x+t)**3+A*(k*x+t)+B,x,modulus=p)
    assert f.gcd(f.diff()).degree()==g.gcd(g.diff()).degree()==f.gcd(g).degree()==0
    assert f.degree()==g.degree()==3
    # Direct counts by the complete square-root table.
    squares=[0]*p
    for y in range(p):
        squares[y*y%p]+=1
    direct=sum(squares[int(f.eval(i))%p]*squares[int(g.eval(i))%p] for i in range(p))
    infinity=squares[int(g.LC())%p]
    assert direct+infinity==N
    # Independent sum from three quadratic quotients using Euler criterion.
    def chi(a):
        t=pow(int(a)%p,(p-1)//2,p)
        return -1 if t==p-1 else t
    def points(poly):
        return p+sum(chi(poly.eval(a)) for a in range(p))+(1 if poly.degree()%2 else 1+chi(poly.LC()))
    n=[points(h) for h in (f,g,f*g)]
    assert sum(n)-2*(p+1)==N
    print(p,'direct affine/infinity:',direct,infinity,'; quotients:',n,'; CM roots:',roots,'; maximum:',N)

run(193,5,94,10,39,102,114,300)
run(283,1,24,2,251,71,202,414)
run(563,1,266,2,363,113,509,750)
