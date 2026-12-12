#!/usr/bin/env python3
# Exact arithmetic in O(-19), written in the basis (1,w), w²=w−5.
from fractions import Fraction as F
from itertools import product
from math import isqrt

def N(x):
 a,b=x; return a*a+a*b+5*b*b

def conj(x):
 a,b=x; return (a+b,-b)

def mul(x,y):
 a,b=x; c,d=y; return (a*c-5*b*d,a*d+b*c+b*d)

def trace(x):
 a,b=x; return 2*a+b

def norm_elements(n):
 if n<0: return
 for y in range(-isqrt(4*n//19),isqrt(4*n//19)+1):
  d=4*n-19*y*y
  if d<0: continue
  s=isqrt(d)
  if s*s==d:
   for z in set((-s,s)):
    if (z-y)%2==0:
      a=(z-y)//2
      assert N((a,y))==n
      yield (a,y)

def norm_vector(m,b,c,x,y):
 return m*N(x)+b*N(y)+trace(mul(mul(conj(x),c),y))

def vals(maxnorm):
 for norm in range(maxnorm+1):
  yield from norm_elements(norm)

def all_shorter(m,b,c,d):
 # Completing the square gives
 #  m·H(x,y) = Norm(m·x+c·y)+d·Norm(y).
 # This is a complete finite test, not a coordinate-box assumption.
 for y in vals((m*m-1)//d):
  for v in vals(m*m-1-d*N(y)):
   cy=mul(c,y)
   x0,x1=v[0]-cy[0],v[1]-cy[1]
   if x0%m==0 and x1%m==0 and (x0 or x1 or any(y)):
    x=(x0//m,x1//m)
    assert norm_vector(m,b,c,x,y)<m
    yield x,y

def forms(d):
 # Real Hermite gives m²≤19d/2. Reduced cross term in m*O
 # has absolute norm at most 25m²/19.
 for m in range(3,isqrt(19*d//2)+1):
  for b in range(m,(19*d+25*m*m)//(19*m)+1):
   for c in sorted(norm_elements(m*b-d)):
    yield (m,b,c),next(all_shorter(m,b,c,d),None)

def crosscheck(d,lis):
 # Independent coefficient norm enumeration with a redundant integer box,
 # and bounded shortest witness search after checking each found witness.
 lhs={h for h,w in lis}
 rhs={(m,b,(a,k)) for m,b,a,k in product(range(3,14), range(3,21),range(-20,21),range(-20,21))
    if 2*m*m<=19*d and b>=m and m*b-N((a,k))==d and 19*N((a,k))<=25*m*m}
 assert lhs==rhs
 xy=list(product(range(-3,4),repeat=2))
 for h,w in lis:
  if w is None: assert all(norm_vector(*h,x,y)>=h[0] for x,y in product(xy,repeat=2) if any(x) or any(y))
  else: assert norm_vector(*h,*w)<h[0]

for d in (6,7,8,9):
 lis=list(forms(d));crosscheck(d,lis);print(d,len(lis),'surviving forms:',[h for h,w in lis if not w])
 if d==6:
  assert {h for h,w in lis if not w}=={(5,5,(-1,2)),(5,5,(1,-2))}
  for h,w in lis: print(*h,'short witness',w)
