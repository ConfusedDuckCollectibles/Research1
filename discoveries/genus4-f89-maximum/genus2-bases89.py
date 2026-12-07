"""All bielliptic genus-two models with 126 rational points over F89."""
from itertools import product
from collections import Counter
from math import comb
from pathlib import Path
from sympy import Poly
from sympy.abc import x
p=89;S=Counter(v*v%p for v in range(p))
D=[]
for A,B,k,z in product((0,1,2),range(1),range(p),(1,3)):
 a,b=[(1,8),(3,34),(13,32)][A]; u=pow(z,-1,p)
 f=[(k**3+a*k+b)%p,0,((3*k*k+a)*u)%p,0,3*k*u*u%p,0,pow(u,3,p)]
 if not f[0]:continue
 P=Poly(sum(c*x**i for i,c in enumerate(f)),x,modulus=p)
 assert P.gcd(P.diff()).degree()==0
 ev=lambda t:sum(c*pow(t,i,p) for i,c in enumerate(f))%p
 N=S[f[-1]]+sum(S[ev(t)] for t in range(p))
 if N!=126:continue
 # Translate a rational split pair to infinity; normalize leading to 1.
 if S[f[-1]]!=2:
  j=next(i for i in range(p) if S[ev(i)]==2)
  g=[sum(f[i]*comb(i,6-h)*pow(j,i-6+h,p) for i in range(6-h,7))%p for h in range(7)]
  assert g[-1]==ev(j);f=g
 v=pow(f[-1],-1,p);f=[q*v%p for q in f]
 F=[f]+[[(q*pow(t,j,p))%p for j,q in enumerate(f)] for t in range(1,p)]
 D.append((a,b,k,z,min(F)))
for r in D:print(*r)
print('models up to this chart normalization',len(set(tuple(f) for a,b,k,z,f in D)))
Path('genus2-89-models.json').write_text(__import__('json').dumps(D)+'\n')
