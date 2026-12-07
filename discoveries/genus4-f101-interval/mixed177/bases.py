from sympy import Poly
from sympy.abc import x
p=101
def survivors(rows):
 for form,b,c,d in rows:
  if form==0:
   if b or (-4*c**3+216)%p:continue
   n=Poly(x**3+c*x+b,x,modulus=p);den=Poly(1,x,modulus=p)
  else:
   if ((b*b-8)*c*c-4*c**3-4*(b**3-24*b)*d-27*d*d+18*b*c*d)%p:continue
   if (-2*b*c*c-4*(-3*b*b+8)*d-18*c*d)%p:continue
   n=Poly(x**3+b*x*x+c*x+d,x,modulus=p);den=Poly(x*x,x,modulus=p)
  orig=n*(n*n+8*den*den)
  sqf=Poly(1,x,modulus=p)*int(orig.LC())
  for fac,k in orig.sqf_list()[1]:
   if k%2:sqf*=fac
  if sqf.degree()!=5:continue
  yield (form,b,c,d),tuple(int(c)%p for c in reversed(sqf.all_coeffs()))
if __name__=='__main__':
 rows=[tuple(map(int,r.split()[1:])) for r in open('all.txt') if r.startswith('pick')]
 for params,f in survivors(rows):print(*params,':',*f)
