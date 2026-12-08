"""Independent F5/F25 necessary gate, with plain prime-field vector arithmetic."""
from itertools import product
P=5
def mul(a,b):
    x,y=a;u,v=b
    return ((x*u-y*v)%5,(x*v+y*u-y*v)%5)
def add(a,b):return ((a[0]+b[0])%5,(a[1]+b[1])%5)
def scl(a,b):return ((a*b[0])%5,(a*b[1])%5)
def setup(n):
    A=list(product(range(5),range(5) if n==2 else (0,)))
    sq={mul(x,x) for x in A}-{(0,0)}
    chi={x:(0 if x==(0,0) else 1 if x in sq else -1) for x in A}
    pts=[]
    for x in A:
        x2=mul(x,x);x3=mul(x2,x);rhs=add(add(x3,scl(3,x)),(2,0))
        for y in A:
            if mul(y,y)==rhs:pts.append([(1,0),x,x2,y,mul(x,y),x3])
    return pts,chi
def count(u,t):
    pts,chi=t
    n=len(pts)+1
    if u[5]:n+=chi[(u[5],0)]
    for row in pts:
        s=(0,0)
        for a,b in zip(u,row):s=add(s,scl(a,b))
        n+=chi[s]
    return n
A=setup(1);B=setup(2)
assert len(A[0])+1==5 and len(B[0])+1==35
pop=[x for x in product(range(5),repeat=6) if x[4] or x[5]]
cand=[x for x in pop if count(x,A)==2]
print(len(pop),len(cand))
res=[x for x in cand if count(x,B)==62]
print('Candidates at N1=2 and N2=62:',res)
assert not res
