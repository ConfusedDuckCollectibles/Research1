import math,re
from fractions import Fraction as F
from ast import literal_eval
from collections import defaultdict,Counter
from functools import lru_cache
import numpy as np
import sympy as S
x=S.symbols('x')
# Use the extrema to restrict possible integral constants, then count exact real roots,
# with intentionally generous floating padding only for candidate generation.
@lru_cache(None)
def quartics(p1,p2):
 a=(p1-8)//2;b=(p2+216-4*p1)//4;e=(a*a-b)//2
 assert 2*a==p1-8 and 4*b==p2+216-4*p1 and 2*e==a*a-b
 out=[]
 for c in range(-864,865):
  A0,B0,C0,D0=4,-3*a,2*e,c
  disc=B0*B0*C0*C0-4*A0*C0**3-4*B0**3*D0-27*A0*A0*D0*D0+18*A0*B0*C0*D0
  if disc<0:continue
  def deriv(t): return ((4*t-3*a)*t+2*e)*t+c
  if disc:
   D=100000
   appr=np.sort(np.roots((A0,B0,C0,D0)).real)
   bounds=[(F(math.floor(t*D)-2,D),F(math.ceil(t*D)+2,D)) for t in appr]
   # The three disjoint rational sign brackets certify all derivative roots.
   assert all(L<U and deriv(L)*deriv(U)<=0 for L,U in bounds)
   assert all(bounds[i][1]<bounds[i+1][0] for i in (0,1))
  else:
   r=sorted(F(t)for t,m in S.roots(A0*x**3+B0*x**2+C0*x+D0).items()for _ in range(m))
   assert len(r)==3 and all(deriv(t)==0 for t in r)
   bounds=[(t,t)for t in r]
  if bounds[0][1]<-6 or bounds[-1][0]>4:continue
  if any(L<-7 or U>5 for L,U in bounds):continue
  def h(t):return ((t-a)*t+e)*t*t+c*t
  # |h'| on [-7,5] is at most 4*7^3+3*|a|*7^2+2*|e|*7+|c|.
  Dbound=4*7**3+3*abs(a)*7**2+14*abs(e)+abs(c)
  y=[(h((L+U)/2),Dbound*(U-L)/2) for L,U in bounds]
  lo=max(-h(-6),-h(4),-y[1][0]-y[1][1],-1296)
  hi=min(-y[0][0]+y[0][1],-y[2][0]+y[2][1],1296)
  for d in range(math.ceil(lo),math.floor(hi)+1):
   f=S.Poly.from_list([1,-a,e,c,d],x)
   if sum(j*p.count_roots(-6,4)for p,j in f.sqf_list()[1])!=4:continue
   q=f*S.Poly(x+4,x)
   fs=[p for p,j in q.factor_list()[1]]
   for mk in range(1,1<<len(fs)-1):
    u=v=S.Poly(1,x)
    for i,g in enumerate(fs):
     if mk>>i&1:u*=g
     else:v*=g
    if abs(u.resultant(v))==1:break
   else:out.append((c,d))
 return out
if __name__=='__main__':
 data=Counter()
 for file in ['scan2.txt','new2.txt']:
  for l in open(file):
   if l.startswith('SURV '):
    vals=l.split(); k=l[5:11]; n1,n2=map(int,vals[-2:])
   elif l.startswith('PASS '):
    vals=l.split();k=('quartic','cubic+rational')[int(vals[1])];n1,n2=map(int,vals[9:11])
   else: continue
   data[k,n1,n2]+=1
 for (k,n1,n2),num in sorted(data.items()):
  p1,p2=(32-n1)//2,(640-n2)//2
  q=quartics(p1,p2);print(k,n1,n2,num,len(q),flush=True)
 print('quartic shapes',quartics.cache_info())
