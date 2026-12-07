from itertools import product
from sympy import Poly,factor,Rational
from sympy.abc import x
q=61
for a,b,c in product(range(1,19),range(1,22),range(1,10)):
 f=Poly(x**4-7*x**3+a*x*x-b*x+c,x)
 r=f.intervals(eps=Rational(1,10**8))
 if sum(n for _,n in r)!=4:continue
 if any(hi<=0 or lo>=6 for (lo,hi),m in r):continue
 for (lo,hi),m in r:
  assert 0<lo<=hi<7 # exact disjoint rational bounds
 if any((16-hi)**2>4*q for (lo,hi),m in r):continue
 assert all((16-lo)**2<4*q for (lo,hi),m in r)
 print(f.as_expr(),'=>',factor(f.as_expr().subs(x,x+16)))
