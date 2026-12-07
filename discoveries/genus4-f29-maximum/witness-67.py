from sympy import Poly
from sympy.abc import x
q=29
f=Poly(x**3-3*x+18,x,modulus=q)
a=Poly(7*x**3+6*x*x+2*x-10,x,modulus=q)
assert f.gcd(f.diff()).degree()==0
norm=a*a-f
assert norm.degree()==6 and norm.gcd(norm.diff()).degree()==0
# Norm squarefree implies six simple affine zeros of a+y; infinity has an even pole.
aff=sum((y*y-f.eval(X))%q==0 and (z*z-y-a.eval(X))%q==0
    for X in range(q) for y in range(q) for z in range(q))
infty=sum((z*z-7)%q==0 for z in range(q))
assert aff+infty==67
print('Witness',aff,'affine +',infty,'at infinity; six simple branch zeros; genus four.')
