import profiles,contextlib,io,ast,re,sympy as S
from collections import Counter
from functools import lru_cache
X=S.symbols('u')
@lru_cache(None)
def polys(s,t,d):
 a=(s-2*d)//4;b=(t+54*d-4*s)//16;e2=(a*a-b)//2
 assert 4*a==s-2*d and 16*b==t+54*d-4*s and 2*e2==a*a-b
 assert d==3
 r=[]
 for c in range(-27,28):
  f=S.Poly(X**3-a*X**2+e2*X+c,X)
  if sum(p.count_roots(-3,2)*n for p,n in f.sqf_list()[1])==3:r.append(f)
 return r
def glues(f):
 p,n=f.div(S.Poly(X+3,X))
 if not n.is_zero:return False
 if p.eval(-3)==0:return False
 # Include base elliptic root -2 in the complement.
 red=(p*S.Poly(X+2,X)).sqf_part()
 g=abs(red.eval(-3))
 if g==1:return True
 # Convert order from the complement real Weil polynomial evaluated at 26:
 orde=4**3*(p*S.Poly(X+2,X)).eval(6)
 assert orde>0
 if g==3:return orde%9!=0
 if g==2:return orde%4!=0
 if g==6:return orde%9!=0 and orde%4!=0
 return False
