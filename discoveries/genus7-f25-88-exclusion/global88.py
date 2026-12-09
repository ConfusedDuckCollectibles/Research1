"""Exact reduced-resultant and determinant ledger for the 88-point case."""
from sympy import Symbol, factor_list, gcdex, Poly, prod, ilcm, degree, solve, sympify, factor
from math import isqrt
from collections import Counter
x=Symbol('x')
def rr(f,g):
    a,b,d=gcdex(f,g,x)
    assert d==1
    return ilcm(*([c.q for z in [a,b] for c in Poly(z,x).all_coeffs()]+[1,1]))
triple = [x**4*(x-1)*(x*x-7*x+9),x**4*(x**3-8*x*x+17*x-9),x**4*(x-3)*(x*x-5*x+3)]
surface=x**5*(x-4)**2
splitcover=x**3*(x-3)**2*(x-1)**2
ell4=x**4*(x-4)*(x-2)**2
halffour=x**3*(x-2)**4
special = [(surface,4,"surface4"),(splitcover,3,"split-cover"),
           (ell4,4,"elliptic4"),(halffour,4,"two-primary4")]
def stages(p):
    factors=factor_list(p,x)[1]
    for m in range(1,(1<<len(factors))-1):
        a=[(f,e) for j,(f,e) in enumerate(factors) if m>>j&1]
        b=[(f,e) for j,(f,e) in enumerate(factors) if not m>>j&1]
        fa=prod(f for f,e in a);fb=prod(f for f,e in b);r=rr(fa,fb)
        if r==1:return ["split"]
        if len(a)==1 and a[0][1]==1 and degree(fa)==1 and r*(36-int(solve(fa,x)[0]))<88:
            return ["elliptic-resultant"]
    assert any(f==x for f,e in factors),factor(p)
    a=next(e for f,e in factors if f==x)
    B=prod(f**e for f,e in factors if f!=x)
    r=abs(int(prod(f.subs(x,0) for f,e in factors if f!=x)))
    N=abs(int(B.subs(x,0)))
    d=[i for i in range(2,isqrt(N)+1) if N%(i*i)==0 and all(r%prime==0 for prime,e in factor_list_int(i))]
    if not d:return ["determinant"]
    out=[]
    for i in d:
        if i==2:out.append("involution2")
        elif 7-a==1 and i*(36-int(solve(B,x)[0]))<88:out.append("elliptic-determinant")
        elif 7-a==2 and i<=3:out.append("surface-small")
        elif i==3 and a==4:out.append("quaternion4-d3")
        else:
            j=[tag for candidate,d0,tag in special if d0==i and (p-candidate).expand()==0]
            assert len(j)==1,(factor(p),i)
            out.extend(j)
    return out
def factor_list_int(a):
    from sympy import factorint
    return factorint(a).items()
z=Counter();n=0
for line in open("defect8.out"):
    if not line.startswith('x**7'):continue
    p=sympify(line.partition(' [')[0]);n+=1
    d=stages(p);z.update(d)
    if any(k not in {"split","elliptic-resultant","determinant","involution2","elliptic-determinant","surface-small"} for k in d):
        print(factor(p),d)
assert n==184
print(n,dict(sorted(z.items())))
