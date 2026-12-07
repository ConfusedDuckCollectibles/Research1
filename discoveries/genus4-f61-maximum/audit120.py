"""Direct local replay, separate from the cover scanner."""
from sympy import Poly
from sympy.abc import x
from math import comb
p=61
F=[1,57,42,2,47,19,1]; A=[7,12,-1,-27,-2]; B=[8,2]
def f(s,X):return sum(c*X**j for j,c in enumerate(s))%p
def shift(s,X,n):return [sum(c*comb(j,k)*pow(X,j-k,p) for j,c in enumerate(s) if j>=k)%p for k in range(n)]
def root(w,r):
 s=[r]
 for k in range(1,len(w)):s.append((w[k]-sum(s[j]*s[k-j] for j in range(1,k)))*pow(2*r,-1,p)%p)
 assert all(sum(s[j]*s[k-j] for j in range(k+1))%p==w[k] for k in range(len(w)))
 return s
def lift(m,u):return 1 if m%2 else sum(s*s%p==u for s in range(p))
def valuation(w):return next((k,v%p) for k,v in enumerate(w) if v%p)
good=0;zeros=[]
for X in range(p):
 for y in range(p):
  if y*y%p!=f(F,X):continue
  value=(f(A,X)+f(B,X)*y)%p
  if value:good+=sum(z*z%p==value for z in range(p));continue
  a=shift(A,X,8); s=root(shift(F,X,8),y); b=shift(B,X,8)
  r=[(a[k]+sum(b[j]*s[k-j] for j in range(k+1)))%p for k in range(8)]
  m,u=valuation(r);zeros.append((X,y,m,u,lift(m,u)))
print('nonzero lifts',good,'zero valuations',zeros)
inf=[]
for Y in (1,p-1):
 s=root(F[::-1]+[0]*8,Y)
 # t=1/x; t^4*(A(x)+B(x)y)
 v=[((A[4-i] if i<=4 else 0)+B[1]*s[i]+(B[0]*s[i-1] if i else 0))%p for i in range(12)]
 k,u=valuation(v);inf.append((Y,k-4,u,lift(k-4,u)))
print('infinite valuations',inf)
print('total',good+sum(z[-1] for z in zeros)+sum(z[-1] for z in inf))
FP=Poly(sum(c*x**j for j,c in enumerate(F)),x,modulus=p)
AP=Poly(sum(c*x**j for j,c in enumerate(A)),x,modulus=p)
BP=Poly(sum(c*x**j for j,c in enumerate(B)),x,modulus=p)
H=AP**2-BP**2*FP
assert FP.gcd(FP.diff()).degree()==0
print('norm',H.factor_list())
assert sum(z[-3]%2 for z in zeros)+sum(z[-3]%2 for z in inf)==2

assert good+sum(z[-1] for z in zeros)+sum(z[-1] for z in inf)==118
