"""Independent exact point counts and background identities."""
from sympy import Poly, symbols, isprime
from itertools import product
from fractions import Fraction
from math import comb,isqrt
from flint import acb,arb,ctx
from pathlib import Path
ctx.prec=320
x=symbols('x')
a4,a6=-7370,243528
b2,b4,b6,b8=0,2*a4,1+4*a6,-a4*a4
c4,c6=b2*b2-24*b4,-b2**3+36*b2*b4-216*b6
delta=-b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6
assert c4==353760 and delta==-(67**3) and c4**3-delta*1728==c6**2
assert Fraction(c4**3,delta)==-147197952000
forms={(a,b,(b*b+67)//(4*a)) for a in range(1,isqrt(67//3)+1)
       for b in range(-a,a+1) if (b*b+67)%(4*a)==0 and a<=(b*b+67)//(4*a)
       and not ((abs(b)==a or a==(b*b+67)//(4*a)) and b<0)}
assert forms=={(1,1,17)}
w=(1+acb(0,1)*arb(67).sqrt())/2
j=w.modular_j()
assert j.imag.contains(0) and int(j.real.unique_fmpz())==-147197952000
for d in (2,3,4):
    t=d+1
    found=[]
    for es in product(*(range(1,int(Fraction(t,d)**k*comb(d,k))+1) for k in range(2,d+1))):
        f=Poly.from_list([1,-t]+[(-1)**k*v for k,v in enumerate(es,2)],x)
        if f.is_irreducible and f.count_roots(0,t)==d:found.append(f.as_expr())
    assert found==([x*x-3*x+1] if d==2 else [])
assert all(abs(f.subs(x,1))==1 for f in (x-2,x*x-3*x+1))
bounds={int(p):int(v) for p,m,v in (r.split(',') for r in Path('bounds.csv').read_text().splitlines()[1:])}

def run(p,a,b,A,B,k,t,N):
    assert isprime(p) and bounds[p]>=N
    f=Poly(x**3+a*x+b,x,modulus=p)
    g=Poly((k*x+t)**3+A*(k*x+t)+B,x,modulus=p)
    assert f.degree()==g.degree()==3 and not (f.gcd(f.diff()).degree() or g.gcd(g.diff()).degree() or f.gcd(g).degree())
    roots=[0]*p
    for y in range(p):
        roots[y*y%p]+=1
    affine=sum(roots[int(f.eval(i))%p]*roots[int(g.eval(i))%p] for i in range(p))
    infinity=roots[int(g.LC())%p]
    assert affine+infinity==N
    def chi(n):
        y=pow(int(n)%p,(p-1)//2,p)
        return -1 if y==p-1 else y
    def count(h):
        return p+sum(chi(h.eval(i)) for i in range(p))+(1 if h.degree()%2 else 1+chi(h.LC()))
    parts=list(map(count,(f,g,f*g)))
    assert sum(parts)-2*(p+1)==N
    print(p,'affine, infinity',affine,infinity,'quadratic quotients',parts,'point count',N, 'upper',bounds[p])

run(479,1,128,1,128,52,187,652)
run(887,5,159,1,145,273,225,1122)
run(2179,2,2154,1,1689,1268,1765,2550)
assert bounds[479]==652 and bounds[887]==1122 and bounds[2179]==2550
