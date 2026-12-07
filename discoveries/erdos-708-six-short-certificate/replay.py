from itertools import combinations
from functools import lru_cache
from math import gcd, isqrt, lcm, prod
from collections import Counter
K=(0,1,2,4,5,6)
P=[p for p in range(2,392) if all(p%i for i in range(2,isqrt(p)+1))]
def factor(n):
 d=Counter()
 for p in P:
  if n==1:break
  while n%p==0:d[p]+=1;n//=p
 assert n==1
 return d
F=[Counter()]+[factor(a) for a in range(1,392)]
nonsplit=0
for m in range(72,392):
 c=m//8
 products={a*b for a in range(1,c+1) for b in range(1,c+1) if a*b<=m}
 bad=[a for a in range(2,m+1) if max(F[a])<=c and a not in products]
 nonsplit=max(nonsplit,len(bad));assert len(bad)<6
print('smooth window max nonsplittable',nonsplit,flush=True)

power=[{1}]
for k in range(8):power.append({d*x for d in power[-1] for x in range(1,8) if d*x<=5040})
ct=0
for k in range(1,7):
 for C in combinations(range(1,8),k):
  D=prod(C); h=max(C); u=K[6-k]
  Q=lcm(*(d for d in range(1,h+1) if D%d==0));full=(1<<h)-1
  needed={b for b in range(1<<h) if b.bit_count()<=u}
  for x in range(Q):
   cov=set();ct+=len(needed)
   for mask in range(1<<h):
    j=mask.bit_count()
    if j>8-u:continue
    G=gcd(D,prod(gcd(Q,x+i+1) for i in range(h) if mask>>i&1))
    if D//G not in power[8-u-j]:continue
    comp=full^mask; o=comp
    while True:
     if k-j<=o.bit_count()<=u:cov.add(o)
     if not o:break
     o=(o-1)&comp
   assert cov==needed,(C,x,needed-cov)
assert ct==281724
print('cofactor inverse enumeration cases',ct,flush=True)

residual=[]; tally=0
def prime_test(A,M):
 ex=sum((F[a] for a in A),Counter())
 @lru_cache(None)
 def cover(b,d):
  slots=8-len(b)
  for p,target in ex.items():
   table=[];j=p
   while j<=M:
    table.append((M//j,sum(int(q%j==0)for q in b)));j*=p
   for k in range(slots+1):
    if sum(c+min(k,max(0,m-c)) for m,c in table)>=target:break
   else:return False
   slots-=k
  return True
 for k in range(3):
  for T in combinations(A,k):
   if not cover(T,0):continue
   if k<2 or max(M//z for z in T)>=2 or cover((lcm(*T),),0):return True
 return False
for M in range(9,72):
 forbidden={p for p in P if 11<=p<=M and 3*p>M}
 if F[M].keys()&forbidden:continue
 divisors={x:tuple(v for v in range(2*x,M+1,x)) for x in range(M//8+1,M) if x>=2 and not (F[x].keys()&forbidden)}
 by=sorted(divisors,reverse=True)
 def rec(A,v):
  if len(A)==6:
   ex=Counter(p for a in A for p in F[a] if p>=11)
   if any(c<3 for c in ex.values()):return
   global tally
   tally+=1
   if not prime_test(A,M):residual.append(tuple(sorted(A)))
   return
  for i in range(v,len(by)-(5-len(A))):
   j=by[i]
   if all(k in A for k in divisors[j]):rec(A+(j,),i+1)
 rec((M,),0)
assert tally==32679
assert residual==[(21,35,42,49,63,70)],residual
print('finite max 9-71 cases',tally,'explicit remainder',residual,flush=True)
A=[221,289,299,323,391,437];T=96577
B=[T+i for i in (0,13,19,-23,23,-51,-17,17)]
assert len(set(B))==8 and prod(B)%prod(A)==0 and all(96361<=z<=96797 for z in B)
for z in range(96361,96798):
 if z==T:continue
 assert sum(z%p==0 for p in (13,17,19,23))<=1
 assert z%23**2 and (z==96526)==(z%17**2==0) and z%17**3
assert T==13*17*19*23
print('eight-position sharpness verified',flush=True)
