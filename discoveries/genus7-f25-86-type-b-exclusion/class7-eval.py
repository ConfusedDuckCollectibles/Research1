from collections import Counter
from itertools import product
import json

# Encode a+b*u by a+5*b, u^2=2; y^2=x^3+1; None is O.
F=range(25)
def gf(a,b):return (a%5)+5*(b%5)
A=[[gf(x+y,x//5+y//5) for y in F] for x in F]
M=[[gf((x%5)*(y%5)+2*(x//5)*(y//5),(x%5)*(y//5)+(x//5)*(y%5)) for y in F] for x in F]
N=[next(y for y in F if A[x][y]==0) for x in F]
I=[0]+[next(y for y in F if M[x][y]==1) for x in range(1,25)]
def add(x,y):return A[x][y]
def neg(x):return N[x]
def sub(x,y):return A[x][N[y]]
def mul(x,y):return M[x][y]
def div(x,y):
    assert y
    return M[x][I[y]]
def sq(x):return M[x][x]
def nu(P):return None if P is None else (P[0],neg(P[1]))
def plus(P,Q):
    if P is None:return Q
    if Q is None:return P
    x,y=P; X,Y=Q
    if x==X:
        if Y==neg(y):return None
        assert y==Y
        t=div(mul(3,sq(x)),mul(2,y))
    else:t=div(sub(Y,y),sub(X,x))
    a=sub(sub(sq(t),x),X)
    return (a,sub(mul(t,sub(x,a)),y))
def scale(i,P):
    Q=None
    for _ in range(i):Q=plus(Q,P)
    return Q
E=[None]+[(x,y) for x,y in product(F,repeat=2) if sq(y)==add(mul(sq(x),x),1)]
assert len(E)==36 and all(scale(6,P) is None for P in E)
z=next(x for x in range(2,25) if mul(sq(x),x)==1)
def w(P):return None if P is None else (mul(z,P[0]),P[1])
def wbar(P):return w(w(P))
def image(P,Q):
    # target polarization from x=O,y=O,x=-y,x=w(y), using c=1-w
    return (plus(scale(3,P),plus(Q,nu(w(Q)))),plus(scale(3,Q),plus(P,nu(wbar(P)))))
EE=list(product(E,repeat=2))
im=set(map(lambda PQ:image(*PQ),EE))
assert len(im)==36
def pa(PQ,RS):
    return (plus(PQ[0],RS[0]),plus(PQ[1],RS[1]))
reps=[]; seen=set()
for PQ in EE:
    if PQ not in seen:
        reps.append(PQ)
        seen.update(pa(PQ,h) for h in im)
assert len(reps)==36 and seen==set(EE)
def jets(P):
    # coefficient lists for (1,x,y,x^2,xy) in t mod t^4,
    # multiplied by t^5 at O. Use x-x(P) if y!=0, else y.
    if P is None:return [[0,0,0,0],[0,0,0,1],[0,0,4,0],[0,1,0,0],[4,0,0,0]]
    x,y=P
    if y:
        xj=(x,1,0,0)
        y1=div(mul(3,sq(x)),mul(2,y))
        y2=div(sub(mul(3,x),sq(y1)),mul(2,y))
        yj=(y,y1,y2,div(sub(1,mul(2,mul(y1,y2))),mul(2,y)))
    else:
        xj=(x,0,div(1,mul(3,sq(x))),0)
        yj=(0,1,0,0)
    def jmul(a,b):return [sumf(mul(a[i],b[k-i]) for i in range(k+1)) for k in range(4)]
    return [[1,0,0,0],xj,yj,jmul(xj,xj),jmul(xj,yj)]
def sumf(xs):
    r=0
    for x in xs:r=add(r,x)
    return r
J={P:jets(P) for P in E}
def row(P,Q,ax,by,order=0,qorder=0):
    p=J[plus(P,nu(ax))]
    q=J[plus(Q,nu(by))]
    return [mul(x[order],y[qorder]) for x,y in product(p,q)]
def kernel(rows):
    """Return basis as raw 25-dimensional coordinates of ambient sections."""
    b={}; n=len(rows[0])
    for raw in rows:
        r=raw[:]
        for i in range(n):
            if not r[i]:continue
            if i not in b:
                b[i]=[div(x,r[i]) for x in r]
                break
            c=r[i];q=b[i]
            r=[sub(x,mul(c,y)) for x,y in zip(r,q)]
    basis=[]
    for i in range(n):
        if i in b:continue
        x=[0]*n;x[i]=1
        for j in reversed(sorted(b)):
            x[j]=neg(sumf(mul(e,f) for e,f in zip(x,b[j])))
        assert all(not sumf(mul(e,f) for e,f in zip(x,a)) for a in rows)
        basis.append(x)
    return basis
def dot(a,b):return sumf(mul(x,y) for x,y in zip(a,b))
def compile_rep(a,b,derivs=False):
    # Envelope is V_a + H_b plus two pairs of opposite graphs.
    # It is numerically and linearly O(4O+a) ⊠ O(4O+b).
    ax=scale(5,a);by=scale(5,b)
    # Companion graphs are P=Q and P=-wQ. Restriction degree 10 each.
    # All 36 rational points suffice to certify vanishing identically.
    basis=kernel([row(P,Q,ax,by) for Q in E for P in (Q,nu(w(Q)))])
    assert len(basis)==6
    out=[]
    for P,Q in EE:
        order=(P==Q)+(P==nu(w(Q)))
        ev=row(P,Q,ax,by,order)
        # Along fixed Q, each companion graph has order one in local P parameter.
        val=[dot(ev,v) for v in basis]
        if derivs:
            other=[dot(row(P,Q,ax,by,0,order),v) for v in basis]
            j=next(i for i in range(6) if val[i])
            assert other[j]
            scalar=div(other[j],val[j])
            assert [mul(t,scalar) for t in val]==other
            dx=[dot(row(P,Q,ax,by,order+1,0),v) for v in basis]
            dy=[dot(row(P,Q,ax,by,0,order+1),v) for v in basis]
            out.extend(val+dx+dy)
        else:out.append(val)
    return out
def check_reference():
    V=[0]*25;V[15]=1;V[6]=neg(add(1,z));V[3]=z
    got=[]
    for P,Q in EE:
        result=not dot(row(P,Q,None,None,(P==Q)+(P==nu(w(Q)))),V)
        expected=P is None or Q is None or P==nu(Q) or P==w(Q)
        assert result==expected,(P,Q,result,expected)
        got.append(result)
    return sum(got)
if __name__=='__main__':
    print("E(F25)",len(E),"polarization image",len(im),"twist reps",len(reps),"z",z)
    print("known reducible reference zero count:",check_reference())
    out=[compile_rep(*ab) for ab in reps]
    print("dimension six on all representatives; base-point totals",Counter(sum(not any(v) for v in r) for r in out))
    with open('class7-vectors.json','w') as f:json.dump(out,f,separators=(',',':'))
