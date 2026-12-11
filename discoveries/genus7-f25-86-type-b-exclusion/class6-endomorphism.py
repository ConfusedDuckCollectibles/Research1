import importlib.util
from itertools import product
spec=importlib.util.spec_from_file_location('class7','class7-eval.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
F=m.F
# Work over F625=F25[v]/(v²-e), with e a fixed nonsquare in F25.
e=next(x for x in F if x not in {m.sq(a) for a in F})
FF=range(625)
def add(x,y):return m.add(x%25,y%25)+25*m.add(x//25,y//25)
def neg(x):return m.neg(x%25)+25*m.neg(x//25)
def sub(x,y):return add(x,neg(y))
def mul(x,y):
    a,b=x%25,x//25;c,d=y%25,y//25
    return m.add(m.mul(a,c),m.mul(e,m.mul(b,d)))+25*m.add(m.mul(a,d),m.mul(b,c))
def inv(x):
    a,b=x%25,x//25
    n=m.sub(m.sq(a),m.mul(e,m.sq(b)))
    assert n
    return m.div(a,n)+25*m.div(m.neg(b),n)
def div(x,y):return mul(x,inv(y))
def sq(x):return mul(x,x)
def pw(x,n):
    r=1
    while n:
        if n&1:r=mul(x,r)
        n//=2;x=sq(x)
    return r
def minus(P):return None if P is None else (P[0],neg(P[1]))
def plus(P,Q):
    if P is None:return Q
    if Q is None:return P
    x,y=P;X,Y=Q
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
def w(P):return None if P is None else (mul(m.z,P[0]),P[1])
def j(P):return None if P is None else (pw(P[0],5),pw(P[1],5))
def rr(P):
    Q=plus(P,j(P))
    return plus(Q,scale(2,w(Q)))
def cand(P,r,d):
    if P is None or P[0]==r:return None
    x,y=P
    X=sub(x,r);b=mul(3,sq(r))
    # Quotient via kernel O,(r,0); anti-normalized formula has same y sign here.
    xq=add(add(X,r),div(b,X))
    yq=mul(y,sub(1,div(b,sq(X))))
    return (div(xq,sq(d)),div(yq,mul(sq(d),d)))
root={}
for y in FF:root.setdefault(sq(y),[]).append(y)
E=[None]+[(x,y) for x in FF for y in root.get(add(pw(x,3),1),[])]
assert len(E)==576
assert all(scale(24,P) is None for P in E)
assert all(plus(j(j(P)),scale(5,P)) is None for P in E)
rp=[r for r in F if add(pw(r,3),1)==0]
dp=[d for d in F if pw(d,6)==2]
assert len(rp)==3 and len(dp)==6
checks=[]
for r,d in product(rp,dp):
    out=[cand(P,r,d) for P in E]
    assert all(Q is None or sq(Q[1])==add(pw(Q[0],3),1) for Q in out)
    n=sum(scale(3,Q)==rr(P) for P,Q in zip(E,out))
    if n>72:checks.append((r,d,n))
assert len(checks)==1 and checks[0][2]==576,checks
r,d,_=checks[0]
def s(P):return cand(P,r,d)
assert all(plus(s(s(P)),scale(2,P)) is None for P in E)
assert all((P is None or all(x<25 for x in P)) for P in map(s,m.E))
if __name__=='__main__':
 print('endomorphism s: kernel O and',(r,0),'scale d',d,'marking agrees at 576 points')
