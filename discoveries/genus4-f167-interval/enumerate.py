"""Enumerate candidate real Weil polynomials over F167 by rational isolation."""
from itertools import product
from fractions import Fraction
from sympy import Poly,factor_list,factor,Rational,gcdex,denom,lcm
from sympy.abc import x
from pathlib import Path
q=167;s=26
for N in [266,265]:
 total=4*s+q+1-N
 y=total
 bounds=[int(Fraction(3*y*y,8)),int(Fraction(y**3,16)),int(Fraction(y**4,256))]
 count=0
 for a,b,c in product(*(range(1,v+1) for v in bounds)):
  f=Poly(x**4-y*x**3+a*x*x-b*x+c,x)
  r=f.intervals(eps=Rational(1,10**9))
  if sum(n for _,n in r)!=4 or any(hi<=0 or lo>=y for (lo,hi),m in r):continue
  assert all(0<lo<=hi<y for (lo,hi),m in r)
  if any((s-hi)**2>4*q for (lo,hi),m in r):continue
  assert all((s-lo)**2<4*q for (lo,hi),m in r)
  h=f.as_expr().subs(x,x+s).expand()
  fs=factor_list(h)[1]
  row=[]
  for k in range(1,1<<len(fs)):
   if not k&1 or k==(1<<len(fs))-1:continue
   A=B=AA=BB=1
   for j,(v,m) in enumerate(fs):
    if k>>j&1:A*=v;AA*=v**m
    else:B*=v;BB*=v**m
   U,V,R=gcdex(A,B,x)
   assert R==1 and (U*A+V*B).expand()==1
   l=lcm([denom(c) for g in (U,V) for c in Poly(g,x).all_coeffs()])
   row.append((l,Poly(AA,x).degree(),Poly(BB,x).degree()))
  print(N,factor(h), sorted(row),flush=True)
  count+=1
 print(N,'count',count,flush=True)
