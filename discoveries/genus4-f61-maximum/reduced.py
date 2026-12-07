from itertools import combinations
from pathlib import Path
from sympy import Poly,sympify,factor_list,gcdex,lcm,denom
from sympy.abc import x
for row in Path('weil.out').read_text().splitlines():
 h=sympify(row.split(' => ')[1]); fac=factor_list(h)[1]
 candidates=[]
 for k in range(1,len(fac)):
  for s in combinations(range(len(fac)),k):
   if 0 not in s:continue
   A=B=1;AA=BB=1
   for i,(f,m) in enumerate(fac):
    if i in s:A*=f;AA*=f**m
    else:B*=f;BB*=f**m
   U,V,R=gcdex(A,B,x)
   assert R==1 and (U*A+V*B).expand()==1
   r=lcm([denom(c) for g in (U,V) for c in Poly(g,x).all_coeffs()])
   candidates.append((r,Poly(AA,x).degree(),Poly(BB,x).degree(),AA,BB))
 print(h)
 for c in sorted(candidates,key=lambda c:c[:3]):print(' ',c)
