from sympy import Poly,Matrix,resultant,factor_list
from sympy.abc import x
from fractions import Fraction as Q
f=Poly(x**4+19*x**3+147*x*x+551*x+841,x)
R=lambda p:Poly(p,x).rem(f).as_expr()
t=R(x-Poly(f.as_expr()-841,x).exquo(Poly(x,x)).as_expr()/29)
phi=R(t+10)
assert R(phi**2-phi-1)==0
assert R(x*x-t*x+29)==0
cols=[1,phi,x,R(phi*x)]
basis=Matrix([[Poly(c,x).nth(j) for c in cols] for j in range(4)])
assert abs(basis.det())==Q(1,29)
assert f.discriminant()*basis.det()**2==3725
assert resultant(x*x+19*x+89,-19*x-205,x)==149
for p,n in [(2,16),(3,81),(5,25),(7,49)]:
 assert min(p**g.degree() for g,e in factor_list(f,modulus=p)[1])==n
print('Index relative to Z[pi]: 29; absolute discriminant 3725; class number one.')
