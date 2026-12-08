from itertools import product, combinations
import sympy as s
from math import comb
x,z=s.symbols('x z'); q=61
l,h=s.Rational(37950064,10**8),s.Rational(37950065,10**8)
assert (16-l)**2>244>(16-h)**2
roots=[]
for a,b,c in product(range(19),range(22),range(10)):
 p=s.Poly(z**4-7*z**3+a*z*z-b*z+c,z)
 it=p.intervals(eps=s.Rational(1,10**10))
 if sum(m for _,m in it)!=4:continue
 assert not any(lo<h and hi>l for (lo,hi),_ in it)
 if any(hi<l for (_,hi),_ in it):continue
 roots.append(s.factor(p.as_expr().subs(z,x+16)))
assert len(roots)==11
for f in roots:
 factors=[u for u,v in s.factor_list(f)[1]]
 w=[]
 for j in range(1,len(factors)):
  for zz in combinations(factors,j):
   a=s.prod(zz);b=s.prod(k for k in factors if k not in zz)
   w.append((abs(s.resultant(a,b,x)),a,b))
 print(f, ' split resultant:', min(w,key=lambda f:f[0]) if w else None)
# Fiber-product witness. Common branch outside roots is exactly infinity;
# finite roots are disjoint, giving seven geometric branch points.
f=x**3+4;g=x**3+23*x*x+25*x+36
fp,gp=s.Poly(f,x,modulus=q),s.Poly(g,x,modulus=q)
assert s.gcd(fp,gp).degree()==s.gcd(fp,fp.diff()).degree()==s.gcd(gp,gp.diff()).degree()==0
w=[0]+[1 if pow(a,30,q)==1 else -1 for a in range(1,q)]
n=2+sum((1+w[int(f.subs(x,a))%q])*(1+w[int(g.subs(x,a))%q]) for a in range(q))
assert n==118
print(n,'points on the known genus-four example')
