"""Alternate Gaussian reduction formulas, plus direct genus-4 witness checks."""
from itertools import product
from math import isqrt
from sympy import Matrix,I,Poly,gcd
from sympy.abc import x
from collections import Counter

def s(n):
    return range(-(n//2),n-n//2)
def norms(M,norm):
    R=M.inv()
    a=[isqrt(int(norm*R[i,i])) for i in range(3)]
    for t in product(*(tuple(product(range(-k,k+1),repeat=2)) for k in a)):
        z=Matrix([u+I*v for u,v in t])
        if (z.H*M*z)[0].expand()==norm:
            yield z

T=Matrix([[2,1-I,1-I],[1+I,2,1],[1+I,1,2]])
for d in (2,3):
    c=Counter()
    for a in range(1,3):
        # Hermite bound; a=1 cases split and need no reconstruction.
        if a==1:
            continue
        for b in range(1,isqrt(2*a*d)+1):
            for u,v in product(s(b),repeat=2):
                S=(a*d+u*u+v*v)
                if S%b:
                    continue
                S=Matrix([[b,u+v*I],[u-v*I,S//b]])
                for rr in product(tuple(product(s(a),repeat=2)),repeat=2):
                    R=Matrix([[i+j*I for i,j in rr]])
                    K=(S+R.H*R)/a
                    if not all(w.as_real_imag()[0].is_Integer and w.as_real_imag()[1].is_Integer for w in K):
                        continue
                    M=Matrix([[a]]).row_join(R).col_join(R.H.row_join(K))
                    assert M.det().expand()==d
                    if next(norms(M,1),None) is not None:
                        c["norm one"]+=1
                        continue
                    assert d==2, M
                    W=list(norms(M,2))
                    for first in W:
                        S1=(first.H*M)
                        good=[v for v in W if (S1*v)[0].expand()==1-I]
                        z=next(((b,c) for b in good for c in good
                                if (b.H*M*c)[0].expand()==1),None)
                        if z:
                            U=Matrix.hstack(first,*z)
                            assert (U.H*M*U-T).applyfunc(lambda x:x.expand())==Matrix.zeros(3)
                            assert (U.det()*U.det().conjugate()).expand()==1
                            break
                    else:
                        raise AssertionError(M)
                    c["Gaussian D6"]+=1
    print("first vector two; determinant",d,c)

q=101
f=Poly(x**3+x+14,x,modulus=q)
g=Poly(x**3+9*x**2+78*x+79,x,modulus=q)
assert gcd(f,g).degree()==gcd(f,f.diff()).degree()==gcd(g,g.diff()).degree()==0
num=Counter(i*i%q for i in range(q))
finite=sum(num[int(f.eval(i))%q]*num[int(g.eval(i))%q] for i in range(q))
assert finite==174
print("witness:",finite,"affine and 2 at infinity, total 176")
