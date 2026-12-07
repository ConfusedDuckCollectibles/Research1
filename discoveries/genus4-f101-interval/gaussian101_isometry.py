"""Explicit norm-two Gaussian basis checks in determinant-two and three."""
from collections import Counter
from itertools import product
from math import isqrt
from sympy import Matrix,I
from gaussian101 import enum

def mat(H):
    return Matrix([[a+b*I for a,b in row] for row in H])
def vectors(M,k):
    z=M.inv()
    n=M.rows
    ranges=[]
    for i in range(n):
        lim=isqrt(int(k*z[i,i]))
        ranges.append(list(product(range(-lim,lim+1),repeat=2)))
    for v in product(*ranges):
        w=Matrix([a+b*I for a,b in v])
        if (w.H*M*w)[0].expand()==k:
            yield w

H0=Matrix([[2,1-I,1-I],[1+I,2,1],[1+I,1,2]])
assert H0.det()==2
for h in enum(3,2):
    M=mat(h)
    if list(vectors(M,1)):
        continue
    V=list(vectors(M,2))
    for p in V:
        a=p.H*M
        Q=[q for q in V if (a*q)[0].expand()==1-I]
        for q in Q:
            b=q.H*M
            r=next((r for r in Q if (b*r)[0].expand()==1),None)
            if r is not None:
                U=Matrix.hstack(p,q,r)
                assert (U.H*M*U-H0).applyfunc(lambda z:z.expand())==Matrix.zeros(3)
                assert (U.det()*U.det().conjugate()).expand()==1
                print(h,'->',U.tolist())
                break
        else:
            continue
        break
    else:
        raise AssertionError(h)
for delta in [3]:
    c=Counter()
    for h in enum(3,delta):
        M=mat(h)
        assert M.det().expand()==delta
        if list(vectors(M,1)):
            c["decomposable"]+=1
            continue
        c["min2"]+=1
        print(delta,h)
    print(delta,c)
