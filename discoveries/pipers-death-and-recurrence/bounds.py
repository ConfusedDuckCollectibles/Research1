from fractions import Fraction as F
from math import floor, sqrt
from statistics import NormalDist
T,C=744,716
def set_overlap(n,a,b):
 return max(0,a+b-n),min(a,b)
def union_range(n,a,b):
 l,h=set_overlap(n,a,b);return a+b-h,a+b-l
def both_favorable(n,excellent,recurrence):
 l,h=set_overlap(n,excellent,recurrence);return excellent-h,excellent-l
def contrasts(t,c):
 lo,hi=F(t[0],T)-F(c[1],C),F(t[1],T)-F(c[0],C)
 assert (lo,hi)==(min(F(i,T)-F(j,C) for i in range(t[0],t[1]+1) for j in range(c[0],c[1]+1)),max(F(i,T)-F(j,C) for i in range(t[0],t[1]+1) for j in range(c[0],c[1]+1)))
 return [round(float(x)*100,5) for x in (lo,hi)]
for label,t,c in [
 ('Any recurrence', (24,24),(74,74)),
 ('Recurrence or death',union_range(T,24,7),union_range(C,74,5)),
 ('mRS 0-1 plus recurrence free',both_favorable(T,435,24),both_favorable(C,359,74)),
 ('Ischemic stroke alone', (0,24),(0,74)),
]:
 print(label,t,c,contrasts(t,c))
def wilson(x,n):
 z=NormalDist().inv_cdf(.975);p=x/n;d=1+z*z/n;offset=z*sqrt(p*(1-p)/n+z*z/(4*n*n))
 return ((p+z*z/(2*n)-offset)/d,(p+z*z/(2*n)+offset)/d)
def newcombe(x,y):
 p=x/T;q=y/C;l1,u1=wilson(x,T);l2,u2=wilson(y,C)
 return [100*(p-q-sqrt((p-l1)**2+(u2-q)**2)),100*(p-q+sqrt((u1-p)**2+(q-l2)**2))]
print('Compatible completion: min joint-functional',newcombe(411,359))
print('Compatible completion: weakest recurrence-or-death',newcombe(31,74))
print('Minimum control TIA-only to erase lower recurrence-stroke risk',74-floor(F(24*C,T)))
# Independent integer enumeration of each feasible 2×2 completion.
def replay(n, a, b, positive_joint):
 ans = set()
 for both in range(n+1):
  cells = (both, a-both, b-both, n-a-b+both)
  if min(cells)>=0:
   ans.add(cells[1] if positive_joint else n-cells[3])
 return min(ans), max(ans)
for n,r,d,f in [(T,24,7,435),(C,74,5,359)]:
 assert replay(n,r,d,False)==union_range(n,r,d)
 assert replay(n,f,r,True)==both_favorable(n,f,r)
# Stroke-alone reversal threshold for the maximum possible treated stroke count.
compatible = [tia_only for tia_only in range(75)
              if F(24,T)>=F(74-tia_only,C)]
assert min(compatible)==51
