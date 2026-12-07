"""Audit integral Gaussian polarized automorphism witnesses exactly."""
import ast
from collections import Counter
from pathlib import Path
from sympy import Matrix,eye,I
from gaussian101 import enum
from independent import norms
def exact(A):return A.applyfunc(lambda z:z.expand())
def matrix(h):return Matrix([[a+b*I for a,b in row] for row in h])
def frompairs(u):
    assert len(u)==18
    return Matrix(3,3,[a+b*I for a,b in zip(u[::2],u[1::2])])
def rank_mod_1i(h):
    p={}
    for row in h:
        m=sum(((a+b)%2)<<i for i,(a,b) in enumerate(row))
        while m:
            k=m.bit_length()-1
            if k in p:m^=p[k]
            else:p[k]=m;break
    return len(p)
L={}
for line in Path(__file__).with_name("det4_witnesses.txt").read_text().splitlines():
    a,t,b=line.split(" ",2)
    intervals=b.split(") ")[:1 if t=="order3" else 3]
    L[int(a)]=(t,[frompairs(ast.literal_eval(w.strip().rstrip(") ")+")")) for w in intervals])
k=Counter()
for a,h in enumerate(enum(3,4)):
    H=matrix(h)
    assert H.det().expand()==4
    if rank_mod_1i(h)!=2:continue
    if next(norms(H,1),None) is not None:continue
    t,U=L.pop(a)
    for X in U:
        assert exact(X.H*H*X)==H
        Y=exact((X-eye(3))*H.inv())
        assert all(b.is_Integer for z in Y for b in z.as_real_imag())
    if t=="order3":
        X,=U
        assert X!=eye(3) and X.trace()==0 and exact(X**3)==eye(3)
    else:
        X,Y,Z=U
        assert exact(X*Y)==Z
        assert all(M!=eye(3) and M.trace().as_real_imag()[0]>=1 for M in U)
    k[t]+=1
assert not L and k=={"order3":12,"pair":4}
print("Rank-three det-four certificates",k)

# Gaussian binary determinant-two and three, using the independent
# rank-two reduced first vector and determinant equation.
def reduced(d):
    from math import isqrt
    for a in range(1,isqrt(2*d)+1):
        for u in range(-(a//2),a-a//2):
            for v in range(-(a//2),a-a//2):
                if (d+u*u+v*v)%a:continue
                yield Matrix([[a,u+v*I],[u-v*I,(d+u*u+v*v)//a]])

D4=Matrix([[2,1-I],[1+I,2]])
A2=Matrix([[2,-1],[-1,2]])
for H in reduced(2):
    if min(H[0,0],H[1,1])==1:continue
    assert H in (D4, Matrix([[2,-1-I],[-1+I,2]]))
    S=Matrix([[1,0],[0,-1]])
    assert S.H*H*S!=H # need the D4 realization, not a diagonal sign in this basis
for H in reduced(3):
    if min(H[0,0],H[1,1])==1:continue
    S=eye(2) if H[0,1]==-1 else Matrix.diag(1,-I)
    assert exact(S.H*H*S)==A2
U=Matrix([[0,-1],[1,-1]])
assert U.H*A2*U==A2 and U**3==eye(2) and U.trace()==-1
assert all(r.is_Integer for r in (U-eye(2))*A2.inv())
print("Gaussian binary forms and trace-minus-one factor for the etale triple cover verified")
