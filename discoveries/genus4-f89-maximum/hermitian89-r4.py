"""Rank-four, fully nonmaximal lattice sector: short elliptic-map tests."""
from itertools import product
from collections import Counter
from functools import lru_cache
import runpy
from pathlib import Path
from math import isqrt
import json
import numpy as np
from sympy import Matrix,I,sqrt
A=runpy.run_path('hermitian89-enum.py')
enum=A['enum']
@lru_cache(None)
def shell(d):
 return [(a,b) for a in range(-isqrt(d),isqrt(d)+1)
         for b in range(-isqrt(d//2),isqrt(d//2)+1) if a*a+2*b*b<=d]
def shorts(H,n=2):
 G=Matrix([[a+I*sqrt(2)*b for a,b in row] for row in H])
 inv=G.inv()
 limits=[int(n*inv[j,j].expand().simplify()) for j in range(4)]
 P=np.array(list(product(*(shell(k) for k in limits))),dtype=np.int32)
 x,y=P[:,:,0],P[:,:,1]
 B=np.array(H,dtype=np.int32)
 T=x@B[:,:,0] + 2*y@B[:,:,1]
 Z=y@B[:,:,0] - x@B[:,:,1]
 norms=(T*x+2*Z*y).sum(axis=1)
 assert np.all(norms>=0)
 return P[norms==1],P[norms==2]
def bits(x):return sum(int(v%2)<<j for j,v in enumerate(x))
rows=[]
S=Counter()
for H in enum(4,1):
 one,two=shorts(H)
 R=np.array([[a%2 for a,b in row] for row in H],dtype=int)
 L=tuple(bits(row) for row in R)
 assert len({tuple(((i&r).bit_count()%2 for r in L)) for i in range(16)})==16
 V=[(bits(v[:,0]),bits(v[:,1])) for v in two]
 V3=[(bits(v[:,0]),bits(v[:,0]+v[:,1])) for v in one]
 V6=[(bits(v[:,0]),bits(v[:,0]+v[:,1])) for v in two]
 records=[]
 for C in product(range(16),repeat=4):
  if any(((L[i]&C[j]).bit_count()+(L[j]&C[i]).bit_count()+H[i][j][1])%2 for i in range(4) for j in range(i)):
   continue
  def contains(u,v):
   s=0
   for j in range(4):
    if u>>j&1:s^=C[j]
   return s==v
  n1=sum(contains(bits(v[:,0]),bits(v[:,1])) for v in one)
  n2=sum(contains(u,v) for u,v in V)
  n3=sum(contains(u,v) for u,v in V3)
  n6=sum(contains(u,v) for u,v in V6)
  key='reject-degree1' if n1 or n3 else ('maximal-elliptic-degree2' if len(one) else 'nonmaximal-elliptic-degree2' if n2 else 'other-nonmaximal-elliptic-degree2' if n6 else 'not-covered')
  S[key]+=1;records.append((list(C),key,n1,n2))
 assert len(records)==1024
 rows.append([H,len(one),len(two),dict(Counter(v[1] for v in records))])
print(dict(S),flush=True)
Path('hermitian89-r4-summary.json').write_text(json.dumps(rows,indent=1)+'\n')
