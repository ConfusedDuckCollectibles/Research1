from math import factorial,comb
from fractions import Fraction as Q
from sympy import Poly,Symbol
import itertools
import sys
x=Symbol('x');n=7;b=int(sys.argv[1]) if len(sys.argv)>1 else 8
def allreal(c):
 P=Poly.from_list(c,x)
 return sum(q.count_roots(0,2*10)*e for q,e in P.sqf_list()[1])==P.degree()
acc=[[1,-b]]
for i in range(2,n+1):
 lim=Q(comb(n,i))*Q(b,n)**i;lim=lim.numerator//lim.denominator
 out=[]
 for a in acc:
  for j in range(lim+1):
   v=a+[(-1)**i*j];c=[v[k]*factorial(n-k)//factorial(i-k) for k in range(i+1)]
   if allreal(c):out.append(v)
 acc=out
 print(i,len(acc),flush=True)
for a in acc:
 P=Poly.from_list(a,x)
 H=Poly(P.as_expr().subs(x,x+10),x);coeff=H.all_coeffs()
 # full polynomial Frobenius roots alpha, q/alpha. Multiplication by x^7 removes Laurent exponents
 import sympy as sp
 Z=Poly(sp.expand(x**n*H.as_expr().subs(x,x+25/x)),x)
 s=[]
 for j,c in enumerate(Z.all_coeffs()[1:7],1):s.append(-j*c-sum(Z.all_coeffs()[k]*s[j-k-1] for k in range(1,j)))
 N=[25**j+1-s[j-1] for j in range(1,7)]
 nclosed=[0]+N
 for j in range(1,7):
  for k in range(1,j):
   if j%k==0:nclosed[j]-=nclosed[k]
  assert nclosed[j]%j==0
 if min(nclosed)>=0:print(P.as_expr(),P.factor_list()[1])

