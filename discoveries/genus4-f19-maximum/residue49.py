"""Independent finite audit of the support cases in the N=49 proof."""
from itertools import combinations,product
from collections import Counter

def mul(a,b):
 u,v=a&1,a>>1; x,y=b&1,b>>1
 return ((u*x+v*y)&1) | (((u*y+v*x+v*y)&1)<<1)
def add(a,b):
 return tuple(x^y for x,y in zip(a,b))
def sc(a,c):return tuple(mul(x,c) for x in a)
def span(vectors,scalars):
 V={(0,0,0)}
 for v in vectors:V={add(w,sc(v,c)) for w in V for c in scalars}
 return V
def dot(a,b,i):
 ans=0
 for x,y in zip(a[:3-i],b[:3-i]):ans^=mul(mul(x,x),y)
 return ans
def norm_support(u):return tuple(i for i,a in enumerate(u) if a)
allv=list(product(range(4),repeat=3))[1:]
for i in (0,1):
 U=set()
 W={(0,0,0)} if i==0 else {(0,0,j) for j in range(4)}
 Wbasis=[] if i==0 else [(0,0,1),(0,0,2)]
 for vecs in combinations(allv,3-i):
  if len(span(vecs+tuple(Wbasis),range(4)))!=64:continue
  if any(dot(u,v,i)>1 for u,v in combinations(vecs,2)):continue
  V=frozenset(span(vecs+tuple(Wbasis),(0,1)))
  assert W<=V and len(V)==2**(3+i)
  U.add(V)
 counts=Counter()
 for V in U:
  for support in list(combinations(range(3),1))+list(combinations(range(3),2))+[(0,1,2)]:
   s=frozenset(support)
   if i==0 and len(s)<3: # sign isometry, diagonal signs invisible to the 2-residues
    for x in product(range(3),repeat=3):
     if sum(x[j] for j in s)%3:continue
     assert sum(-x[j] for j in s)%3==0
    counts['sign']+=1;continue
   if i==1 and 2 not in s: counts['O-degree-1']+=1;continue
   if i==1 and s!={0,1,2}:counts['O-degree-2']+=1;continue
   # signs of units can always achieve cancellation in two active coordinates.
   assert any(len(norm_support(u))==2 for u in V if i==0 or not u[2])
   counts['R-degree-2']+=1
 print(i, len(U), dict(counts))
