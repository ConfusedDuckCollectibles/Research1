from elliptic import *
from sympy import Poly, symbols
X=symbols('x')
nonsq=next(i for i,e in enumerate(chi) if e==-1)
for j,(a,b,pts) in curves.items():
 for r in range(p):
  if (r*r*r+a*r+b)%p==0:continue
  for n in (1,nonsq):
   coeff=[(r*r*r+a*r+b)%p,0,n*(3*r*r+a)%p,0,3*r*n*n%p,0,n**3%p]
   values=[sum(c*pow(x,i,p) for i,c in enumerate(coeff))%p for x in range(p)]
   N=p+1+chi[coeff[-1]]+sum(chi[u] for u in values)
   if N==126:print(j,a,b,r,n,coeff,'rational Weierstrass',[i for i,u in enumerate(values) if not u])
