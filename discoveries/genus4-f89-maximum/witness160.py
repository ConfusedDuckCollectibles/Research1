from sympy import Poly
from sympy.abc import x
from collections import Counter
p=89
A=Poly(x**3+3*x,x,modulus=p)
B=Poly(x**3+13*x*x-22*x+28,x,modulus=p)
F=A*B
assert F.gcd(F.diff()).degree()==0
S=Counter(y*y%p for y in range(p))
n=sum(S[int(A.eval(v))%p]*S[int(B.eval(v))%p] for v in range(p))
assert n==158
print('Howe witness:',n,'affine + 2 at infinity; 7 tame branch points, genus 4')
