"""Exact overlap calculation and momentum-grid replay; standard library only."""
from collections import defaultdict
from fractions import Fraction as F
from math import cos, hypot, pi, sqrt, tanh

def add(*terms):
    z=defaultdict(F)
    for p in terms:
        for key,v in p.items(): z[key]+=v
    return dict(z)

def mul(*terms):
    z={(0,0):F(1)}
    for p in terms:
        w=defaultdict(F)
        for (x,y),v in z.items():
            for (u,k),a in p.items():w[x+u,y+k]+=v*a
        z=dict(w)
    return z

def sc(c,p): return {k:c*x for k,x in p.items()}

def axis(j,index):
    a,b=(j,0) if index==0 else (0,j)
    return {(a,b):F(1,2),(-a,-b):F(1,2)}

x1,y1,x2,y2=[axis(j,i) for j in (1,2) for i in (0,1)]
chi=add({(0,0):F(7)},sc(F(1,5),add(mul(x1,y1),mul(x2,y2))),
        sc(F(3,2),add(x1,y1,sc(-1,mul(x1,y2)),sc(-1,mul(x2,y1)))))

def integrate(poly):return poly.get((0,0),F(0))

def analytic(sign):
    f,g=[add(x1,sc(sign,y1)),add(x2,sc(sign,y2))]
    assert integrate(mul(f,f))==integrate(mul(g,g))==1 and integrate(mul(f,g))==0
    return [integrate(mul(chi,f,f)),integrate(mul(chi,g,g)),integrate(mul(chi,f,g))]

plus,minus=analytic(1),analytic(-1)
assert plus==[F(71,10),F(71,10),0]
assert minus==[F(69,10),F(69,10),F(3,2)]
threshold=F(142,363)
def det(g):return (plus[0]-minus[0])*(plus[0]-g*minus[1])-g*minus[2]**2
assert det(F(1,4))>0 and det(threshold)==0 and det(F(9,10))<0
assert plus[0]>minus[0] and plus[1]>minus[1]
print("Exact A1 overlaps:",*[str(x) for x in plus],"; B1:",*[str(x) for x in minus])
print("Switch at g =",threshold)

def grid(n,metal):
    k=[(cos(2*pi*j/n),cos(4*pi*j/n)) for j in range(n)]
    q=[0.0]*6
    ll,hh=0.,0.
    for x,u in k:
        for y,v in k:
            if metal:
                e=-2*(x+y)-0.4*x*y-0.8*(u+v)-1.75
                ll=min(ll,e)
                hh=max(hh,e)
                w=tanh(e/0.30)/(2*e) if abs(e)>1e-12 else 1/0.60
            else:
                w=7+(x*y+u*v)/5+1.5*(x+y-x*v-u*y)
                assert w>0
            a,b,c,d=x+y,u+v,x-y,u-v
            for i,z in enumerate((a*a,b*b,a*b,c*c,d*d,c*d)):q[i]+=w*z
    if metal: assert ll<0<hh
    return [v/(n*n) for v in q]

def eigen(q,g):
    a,b,c=q
    return (a+g*b+hypot(a-g*b,2*sqrt(g)*c))/2

assert all(abs(x-float(y))<1e-11 for x,y in zip(grid(24,False),plus+minus))
old=None
for n in (48,96,192,384):
    q=grid(n,True)
    assert q[0]>q[3] and q[1]>q[4]
    p=[eigen(q[:3],g) for g in (0.15,0.90)]
    m=[eigen(q[3:],g) for g in (0.15,0.90)]
    assert p[0]>m[0] and p[1]<m[1]
    print(f"{n:3d}x{n:<3d} A1/B1 at g=.15: {p[0]:.9f}, {m[0]:.9f}; "
          f"at g=.90: {p[1]:.9f}, {m[1]:.9f}")
    if n==384: assert max(abs(a-b) for a,b in zip(q,old))<1e-8
    old=q
