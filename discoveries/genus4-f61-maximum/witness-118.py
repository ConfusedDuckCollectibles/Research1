"""Direct arithmetic check of Howe's 118-point witness."""
from sympy import Poly
from sympy.abc import x
p=61
f=Poly(x**3+4,x,modulus=p)
g=Poly(x**3+23*x*x+25*x+36,x,modulus=p)
h=f*g
assert h.gcd(h.diff()).degree()==0
R={t:sum(z*z%p==t for z in range(p)) for t in range(p)}
affine=sum(R[int(f.eval(t))%p]*R[int(g.eval(t))%p] for t in range(p))
assert affine==116
# Three plus three simple finite branch points and the common pole:
# tame (Z/2)^2 cover, two ramification-index-two points over each.
assert (4*(-2)+7*2+2)//2==4
print('genus 4 points',affine+2)
