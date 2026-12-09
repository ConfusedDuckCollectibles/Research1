import ast,sys
from functools import lru_cache
from math import lcm
from sympy import factor_list,prod,gcdex,Poly,degree,Symbol
x=Symbol('x')
@lru_cache(None)
def rr(a,b):
 c,d,f=gcdex(a,b,x)
 assert f==1
 return lcm(*[int(v.q) for e in (c,d) for v in Poly(e,x).all_coeffs()],1)
def possible(p,s):
 if int(p.coeff(x,1))%4:return False
 factors=factor_list(p,x)[1]; n=len(factors)
 for k in range(1,2**n-1):
  left=[(f,e) for i,(f,e) in enumerate(factors) if (k>>i)&1]
  right=[(f,e) for i,(f,e) in enumerate(factors) if not (k>>i)&1]
  r=rr(prod(a for a,e in left),prod(a for a,e in right))
  if r==1:return False
  if len(left)==1 and left[0][1]==1 and degree(left[0][0],x)==1:
   a=-int(left[0][0].subs(x,0))
   if r*(36-a)<s:return False
 return True
for data in open(sys.argv[1]).read().splitlines()[1:]:
 a,_,b=data.partition(') ')
 arr=ast.literal_eval(a+')');p=Poly.from_list(arr,x).as_expr()
 if possible(p,26+10*(len(arr)-1)+arr[1]):print(data)
