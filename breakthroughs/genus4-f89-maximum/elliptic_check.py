"""Verify the three trace -18 models and isolate the maximal-order one."""
from data89 import p,BASES,source
def j(A,B):
    return 1728*4*A**3*pow((4*A**3+27*B**2)%p,-1,p)%p
ls=[0]+[1 if pow(x,(p-1)//2,p)==1 else -1 for x in range(1,p)]
def count(A,B):
    return p+1+sum(ls[(x**3+A*x+B)%p] for x in range(p))
def curves_by_scaling():
    seen=set()
    hit=[]
    for A in range(p):
        for B in range(p):
            if (A,B) in seen or (4*A**3+27*B**2)%p==0:continue
            seen.update((A*pow(u,4,p)%p,B*pow(u,6,p)%p) for u in range(1,p))
            if count(A,B)==108:hit.append((A,B))
    return hit
assert curves_by_scaling()==BASES
models=[]
for A,B in BASES:
    self2=[]
    for t in range(p):
        if (t**3+A*t+B)%p:continue
        a=3*t%p
        b=(3*t*t+A)%p
        U=-2*a%p
        V=(a*a-4*b)%p
        A2=(V-U*U*pow(3,-1,p))%p
        B2=(2*pow(U,3,p)*pow(27,-1,p)-U*V*pow(3,-1,p))%p
        assert count(A2,B2)==108
        if j(A2,B2)==j(A,B):
            assert any((A*pow(v,4,p)%p,B*pow(v,6,p)%p)==(A2,B2) for v in range(1,p))
            self2.append(t)
    models.append((j(A,B),self2))
    print((A,B),j(A,B),source((A,B)),'self-2-isogeny kernels',self2)
assert models==[(34,[]),(79,[52]),(24,[])]
