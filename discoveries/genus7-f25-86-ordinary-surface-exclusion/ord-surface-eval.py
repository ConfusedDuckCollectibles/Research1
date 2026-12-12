"""Exact evaluation of the determinant-six ordinary surface section space."""
from itertools import product
from collections import Counter
import json

# F25 = F5[u]/(u^2-2); choose E/F5 of trace +1 so w = Frob5.
F=range(25)
def gf(a,b):return a%5+5*(b%5)
A=[[gf(x+y,x//5+y//5) for y in F] for x in F]
M=[[gf((x%5)*(y%5)+2*(x//5)*(y//5),(x%5)*(y//5)+(x//5)*(y%5)) for y in F] for x in F]
N=[next(y for y in F if A[x][y]==0) for x in F]
I=[0]+[next(y for y in F if M[x][y]==1) for x in range(1,25)]
ab=[(a,b) for a,b in product(range(5),repeat=2) if (4*a**3+27*b*b)%5 and
    1+sum((y*y-x*x*x-a*x-b)%5==0 for x,y in product(range(5),repeat=2))==5]
assert ab==[(3,2),(3,3)],ab
aa,bb=ab[0]
e=next(x for x in F if x not in {M[a][a] for a in F})
FF=range(625)
def add(x,y):return A[x%25][y%25]+25*A[x//25][y//25]
def neg(x):return N[x%25]+25*N[x//25]
def sub(x,y):return add(x,neg(y))
def mul(x,y):
    a,b=x%25,x//25;c,d=y%25,y//25
    return A[M[a][c]][M[e][M[b][d]]]+25*A[M[a][d]][M[b][c]]
def inv(x):
    a,b=x%25,x//25
    nn=A[M[a][a]][N[M[e][M[b][b]]]]
    assert nn
    return M[a][I[nn]]+25*M[N[b]][I[nn]]
def div(x,y):return mul(x,inv(y))
def sq(x):return mul(x,x)
def pw(x,n):
    r=1
    while n:
        if n&1:r=mul(x,r)
        x=sq(x);n//=2
    return r
def ps(a,b):
    if a is None:return b
    if b is None:return a
    x,y=a;X,Y=b
    if x==X:
        if Y==neg(y):return None
        assert y==Y
        t=div(add(aa,mul(3,sq(x))),mul(2,y))
    else:t=div(sub(Y,y),sub(X,x))
    nx=sub(sub(sq(t),x),X)
    return (nx,sub(mul(t,sub(x,nx)),y))
def pn(P):return None if P is None else (P[0],neg(P[1]))
def w(P):return None if P is None else (pw(P[0],5),pw(P[1],5))
def b1(Q):return pn(w(Q))
def b2(Q):return ps(Q,pn(w(Q)))
root={}
for y in FF:root.setdefault(sq(y),[]).append(y)
E4=[None]+[(x,y) for x in FF for y in root.get(add(add(pw(x,3),mul(aa,x)),bb),[])]
E2=[None]+[P for P in E4[1:] if max(P)<25]
assert len(E2)==35 and len(E4)==595
assert sum(Q==w(Q) for Q in E4)==5
# The Hermitian off-diagonal class is -(2w-1). D=3V+G_w+G_(w-1)-5H.
# Adding G_-w+G_(1-w) gives an envelope linearly equivalent to 7V+15H.
def mon(n):return sorted([(2*i,i,0) for i in range(n//2+1)]+[(2*i+3,i,1) for i in range((n-3)//2+1)])
assert len(mon(7))==7 and len(mon(15))==15
def sf(xs):
    z=0
    for y in xs:z=add(z,y)
    return z
def jprod(a,b,d):
    return [sf(mul(a[i],b[k-i]) for i in range(k+1)) for k in range(d)]
def vals(P,n,d=1):
    m=mon(n)
    if P is None:
        return [[(4 if y else 1) if k==n-o else 0 for k in range(d)] for o,x,y in m]
    x,y=P
    if d==1:return [[mul(pw(x,i),y if j else 1)] for o,i,j in m]
    assert d==4
    if y:
        q1=div(add(mul(3,sq(x)),aa),mul(2,y))
        q2=div(sub(mul(3,x),sq(q1)),mul(2,y))
        q3=div(sub(1,mul(2,mul(q1,q2))),mul(2,y))
        X=[x,1,0,0];Y=[y,q1,q2,q3]
    else:
        X=[x,0,div(1,add(mul(3,sq(x)),aa)),0]
        Y=[0,1,0,0]
    s=[[1,0,0,0]]
    for j in range(1,n//2+1):s.append(jprod(s[-1],X,4))
    return [jprod(s[i],Y,4) if j else s[i] for o,i,j in m]
def row(P,Q,k=0,h=0):
    X=vals(P,7,4 if k else 1);Y=vals(Q,15,4 if h else 1)
    return [mul(x[k],y[h]) for x,y in product(X,Y)]
def kernel(rows):
    ga={};n=len(rows[0])
    for row in rows:
        z=row[:]
        for j in range(n):
            if not z[j]:continue
            if j not in ga:
                ga[j]=[M[c][I[z[j]]] for c in z]
                break
            u=z[j];g=ga[j]
            for i in range(j,n):z[i]=A[z[i]][N[M[u][g[i]]]]
    out=[]
    for j in range(n):
        if j in ga:continue
        v=[0]*n;v[j]=1
        for i in sorted(ga,reverse=True):
            v[i]=neg(dot(v,ga[i]))
        assert all(dot(v,z)==0 for z in rows)
        out.append(v)
    return out
def dot(a,b):return sf(M[x][y] for x,y in zip(a,b))
def gentr(Qs):
    rows=[]
    for Q in Qs:
        for P in (b1(Q),b2(Q)):
            z=row(P,Q)
            rows.extend([[v%25 for v in z],[v//25 for v in z]])
    return rows
base=kernel(gentr(E4[:77]))
assert len(base)==6
assert base==kernel(gentr(E4[-79:]))
all_points=list(product(E2,repeat=2))
vecs=[];jets=[]
for P,Q in all_points:
    k=(P==b1(Q))+(P==b2(Q))
    v=[dot(row(P,Q,k),x) for x in base]
    assert any(v)
    v2=[dot(row(P,Q,k+1),x) for x in base]
    # For the second derivative, mixed coefficient P^k Q can be used for all k.
    # If local f(P,Q)=U(P,Q)*section with U the companion product,
    # at a value-zero and P-derivative-zero point this coefficient is U_k*section_Q:
    # U along P at Q0 is order k, U_Q has order at least k-1.
    v3=[dot(row(P,Q,k,1),x) for x in base]
    vecs.append(v);jets.extend(v+v2+v3)
with open('ord-surface-rows.bin','wb') as f:f.write(bytes(x for v in vecs for x in v))
with open('ord-surface-jets.bin','wb') as f:f.write(bytes(jets))
print('E/F5 coefficients',aa,bb,'E(F25)',len(E2),'E(F625)',len(E4))
print('ambient',len(base[0]),'kernel',len(base),'positive evaluation columns',len(vecs))
print('companion multiplicities',Counter((P==b1(Q))+(P==b2(Q)) for P,Q in all_points))
