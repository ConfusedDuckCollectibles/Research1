"""Exact check of the small positive real-Weil polynomials used in the proof."""
from itertools import product
from math import comb
from fractions import Fraction
from sympy import Poly, symbols
x=symbols("x")
def real_options(s):
    if s==0:return {Poly(1,x)}
    candidates=set()
    for m in range(1,min(5,s)+1):
        sizes=[1+int(comb(m,j)*Fraction(s,m)**j) for j in range(2,m+1)]
        for v in product(*(range(1,k) for k in sizes)):
            f=Poly.from_list([1,-s]+[(-1)**i*c for i,c in enumerate(v,2)],x)
            if sum(q.count_roots(0,s)*k for q,k in f.sqf_list()[1])==m:
                candidates.add(f)
    return candidates
expected=[
    {1}, {x-1}, {x-2,(x-1)**2},
    {x-3,(x-1)*(x-2),x*x-3*x+1,(x-1)**3},
    {x-4,x*x-4*x+1,x*x-4*x+2,(x-3)*(x-1),(x-2)**2,
     (x-1)*(x*x-3*x+1),(x-2)*(x-1)**2,(x-1)**4},
]
for s,L in enumerate(expected):
    S=real_options(s);assert S=={Poly(z,x)for z in L}
    print(s,":",", ".join(str(p.factor_list()[1]) for p in sorted(S,key=lambda p:(p.degree(),p.all_coeffs()))))
# Size of the Frobenius-plus-five kernel in the nonmaximal part.
for d,c,n in [(1,2,10),(1,3,15),(1,4,20),(2,2,50),(2,4,100)]:
    assert 5**d*c==n
    print("degree, positive constant, kernel order:",d,c,n)
print("For 20, positive n with n^2 dividing 20:",[n for n in range(1,21)if 20%(n*n)==0])
assert [n for n in range(1,21)if 20%(n*n)==0]==[1,2]
assert 2*32<72 and 2*35<72 and 2**4>4 and 2**6//4>4
