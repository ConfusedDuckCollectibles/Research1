from math import isqrt, gcd, prod, lcm, ceil
from itertools import combinations
from functools import lru_cache
def biggestprime(a):
 for p in range(2,isqrt(a)+1):
  while a%p==0:a//=p
  if a==1:return p
 return a
def asplit(a,C):return any(a%u==0 and a//u<=C for u in range(1,min(C,isqrt(a))+1))
bad={}
for M in range(64,392):
 C=M//8
 bad[M]=[a for a in range(2,M+1) if biggestprime(a)<=C and not asplit(a,C)]
print('largest M with >=6 nonsplittable',max((M for M,x in bad.items() if len(x)>=6),default=None),flush=True)
print('some thresholds',[(i,len(bad[i]),bad[i]) for i in (96,112,128,160,192,224,240)],flush=True)
b=[0,1,2,4,5,6]
@lru_cache(None)
def packing(D,k):
 if D==1:return 1
 if k==0:return 10**9
 if k==1:return D
 # minimum common bin capacity for integer factors
 return min((max(t,packing(D//t,k-1)) for t in range(1,D+1) if D%t==0),default=10**9)
maxneed=0; witness=None; counts=0
for n in range(1,7):
 need=0
 for C in combinations(range(1,8),n):
  R=prod(C);h=max(C);Q=lcm(*(x for x in range(1,h+1) if R%x==0));u=b[6-n]
  ALL=(1<<h)-1
  overlap=[o for o in range(1<<h) if o.bit_count()<=u]
  for x in range(Q):
   gg=[gcd(R,gcd(x+j+1,Q)) for j in range(h)]
   vals=[(1,0)]*(1<<h)
   for s in range(1,1<<h):
    t=s&-s;j=t.bit_length()-1;D,k=vals[s^t]
    vals[s]=(gcd(R,D*gg[j]),k+1)
   for O in overlap:
    counts+=1
    co=O.bit_count()
    z=ALL^O;s=z; best=10**9
    while True:
     D,k=vals[s]
     if co+k>=n and k+u<=8:best=min(best,packing(R//D,8-u-k))
     if s==0:break
     s=(s-1)&z
    if best>need:need=best
    if best>maxneed: maxneed=best;witness=(C,Q,x,O)
 print('cofactor size',n,'required max divisor',need,flush=True)
assert counts == 281724 and maxneed == 7
assert all(len(bad[M]) < 6 for M in range(72,392))
print('cofactor coverage',counts,'worst',maxneed, 'witness',witness)
