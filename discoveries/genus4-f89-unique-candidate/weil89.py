import sympy as s
from itertools import product
x=s.symbols('x')
lo=19-2*s.sqrt(89)
def find(n):
 t=90+76-n
 res=[]
 for b,c,d in product(range((3*t*t)//8+1),range(t**3//16+1),range(t**4//256+1)):
  if d==0:continue
  p=s.Poly(x**4-t*x**3+b*x*x-c*x+d,x)
  r=p.real_roots()
  if len(r)==4 and all(lo<=z<=19+2*s.sqrt(89) for z in r):
   f=s.factor(p.as_expr().subs(x,x+19))
   res.append(f)
 return sorted(res,key=str)
for n in (161,162):print(n,find(n))
