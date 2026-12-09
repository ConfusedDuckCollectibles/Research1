import sys
from math import gcd,factorial,comb
from fractions import Fraction
from functools import reduce
n=7
b=int(sys.argv[1])
def trim(a):
 i=0
 while i<len(a) and a[i]==0:i+=1
 return a[i:]
def prem(a,b):
 s=abs(b[0]);sg=1 if b[0]>0 else -1
 while len(a)>=len(b):
  k=a[0]*sg
  a=trim([v*s-(k*b[i] if i<len(b) else 0) for i,v in enumerate(a)])
  if a:
   g=reduce(gcd,a)
   if g>1:a=[v//g for v in a]
 return a
def val(a,x):
 v=0
 for k in a:v=v*x+k
 return v
def variation(signs):
 s=[z>0 for z in signs if z]
 return sum(x!=y for x,y in zip(s,s[1:]))
def allreal(a):
 a=a[:]
 while len(a)>1 and not a[-1]:a.pop()
 while len(a)>1 and val(a,20)==0:
  d=[a[0]]
  for v in a[1:-1]:d.append(d[-1]*20+v)
  assert d[-1]*20+a[-1]==0
  a=d
 if len(a)<2:return True
 seq=[a,[v*(len(a)-1-i) for i,v in enumerate(a[:-1])]]
 while len(seq[-1])>1:
  z=prem(*seq[-2:])
  if not z:break
  seq.append([-v for v in z])
 return variation([q[-1] for q in seq])-variation([val(q,20) for q in seq])==len(a)-len(seq[-1])
if __name__=='__main__':
 acc=[[1,-b]]
 for i in range(2,n+1):
  bound=comb(n,i)*Fraction(b,n)**i
  mul=[factorial(n-k)//factorial(i-k) for k in range(i+1)]
  acc=[v for a in acc for j in range(bound.numerator//bound.denominator+1)
       for v in [a+[(-1)**i*j]] if allreal([c*m for c,m in zip(v,mul)])]
  print(i,len(acc),flush=True)
 from sympy import Poly,Symbol,expand
 x=Symbol('x')
 for a in acc:
  P=Poly.from_list(a,x)
  Z=Poly(expand(x**n*P.as_expr().subs(x,x+25/x+10)),x)
  s=[]
  for j,c in enumerate(Z.all_coeffs()[1:7],1):
   s.append(-j*c-sum(Z.all_coeffs()[k]*s[j-k-1] for k in range(1,j)))
  L=[0]+[25**j+1-s[j-1] for j in range(1,7)]
  for j in range(1,7):
   for k in range(1,j):
    if j%k==0:L[j]-=L[k]
   assert L[j]%j==0
  if min(L)>=0:print(P.as_expr(),P.factor_list()[1])
