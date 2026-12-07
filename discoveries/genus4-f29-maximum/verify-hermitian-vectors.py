"""Independently verify each form's explicit norm-one or norm-two certificate.
All CM ops here use polynomial reduction in the rational Frobenius basis.
"""
from itertools import product
from pathlib import Path
import json
from sympy import Poly, Matrix, invert, QQ
from sympy.abc import x
P=Poly(x**4+19*x**3+147*x*x+551*x+841,x,domain=QQ)
def rr(e):return Poly(e,x,domain=QQ).rem(P).as_expr()
def ii(e):return invert(Poly(e,x,domain=QQ),P).as_expr()
pbar=rr(29*ii(x))
phi=rr(10+x+pbar)
def ff(a):return rr(a[0]+a[1]*phi)
def kk(a):return rr(ff(a[0])+x*ff(a[1]))
def cc(a):return rr(a.subs(x,pbar,simultaneous=True))
basis=Matrix([[Poly(c,x).nth(i) for c in [1,phi,x,rr(phi*x)]] for i in range(4)])
B=basis.inv()
def coeff(a):return tuple(B*Matrix([Poly(rr(a),x).nth(j) for j in range(4)]))
def integral(a):return all(x.q==1 for x in coeff(a))
def mod(a,v):
    z=coeff(rr(a*ii(v)))
    return tuple(j-j.floor() for j in z)
def cosets(a):
    n=a[0]**2+a[0]*a[1]-a[1]**2
    assert n>0
    # The quotient annhilated by N(a): a*N(a)/a is integral.
    assert integral(n*ii(ff(a)))
    seen={}
    for b in product(range(n),repeat=2):
        c=ff(b)
        seen.setdefault(mod(c,ff(a)),c)
    assert len(seen)==n
    return list(seen.values())
def check(A,C,X,Y,nu):
    a,c,v,w=ff(A),kk(C),kk(X),kk(Y)
    b=rr((1+rr(c*cc(c)))*ii(a))
    assert integral(b)
    l=rr(cc(v)*a+cc(w)*cc(c));r=rr(cc(v)*c+cc(w)*b)
    assert rr(l*v+r*w)==ff(nu)
    if nu==[1,0]:
        # v spans a unimodular direct summand.
        return 'decomposable'
    assert nu==[2,0]
    R=tuple(rr(z) for z in (1-v*l,-v*r,-w*l,1-w*r))
    assert all(map(integral,R))
    d,e,f,g=R
    assert rr(d+g)==0 and rr(d*g-e*f)==-1
    assert rr(d*d+e*f)==rr(g*g+e*f)==1
    assert rr(e*(d+g))==rr(f*(d+g))==0
    return 'involution'
cert=json.loads(Path('hermitian-vectors.json').read_text())
seen={}
for a,c,v,w,n in cert:
    key=tuple(a),mod(kk(c),ff(a))
    assert key not in seen
    seen[key]=check(a,c,v,w,n)
expected=set()
for a in product(range(-6,7),range(-3,4)):
    tr=2*a[0]+a[1];n=a[0]**2+a[0]*a[1]-a[1]**2
    if not (0<tr<=7 and n>0):continue
    rs=cosets(a)
    for u,v in product(rs,repeat=2):
        c=rr(u+x*v)
        if integral(rr((1+rr(c*cc(c)))*ii(ff(a)))):
            expected.add((a,mod(c,ff(a))))
assert seen.keys()==expected
from collections import Counter
print('All',len(seen),'residue forms:',dict(Counter(seen.values())))
