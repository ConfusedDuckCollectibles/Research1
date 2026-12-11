"""Necessary tame cyclic Galois profiles over the line, genus seven over F25."""
from math import gcd, lcm
from functools import lru_cache
from collections import defaultdict
def divisors(n):return [d for d in range(1,n+1) if n%d==0]
@lru_cache(None)
def order25(e):
 q=25%e; j=1
 while q!=1: q=q*25%e;j+=1
 return j
def profiles(n,local=True):
 d=divisors(n)[1:]
 def rec(b,j,data):
  if b==0:
   if lcm(*(e for e,n in data))==n:yield data
   return
  if j==len(d):return
  e=d[j]; c=n-n//e
  r=order25(e) if local else 1
  for i in range(0,b//c+1,r):
   yield from rec(b-i*c,j+1,data+((e,i),) if i else data)
 yield from rec(2*n+12,0,())
def quo(n,data):
 out={}
 for d in divisors(n)[:-1]:
  E=2-2*d
  for e,k in data:
   v=e//gcd(e,n//d)
   assert d%v==0
   E+=k*(d-d//v)
  if E<0 or E%2:return None
  out[d]=E//2
 return out
counts=defaultdict(int)
for n in range(2,505):
 if n%5==0:continue
 for p in profiles(n):
  q=quo(n,p)
  if q is None:continue
  counts[n]+=1
  reason=[]
  for d,g in q.items():
   if n//d*min(26*d,26+10*g)<85:reason.append(f"points from degree-{d} genus-{g} quotient")
   if n//d==3 and g==1:reason.append(f"known cyclic cubic bound from degree-{d} elliptic quotient")
  if not reason: print(n,p,q)
print("Profile orders and counts:", sorted(counts.items()))
