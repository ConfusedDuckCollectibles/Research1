"""Exact integral O=Z[sqrt(-2)] reduction; matrix overcounts (not Jacobians)."""
from functools import lru_cache
from itertools import product
from collections import Counter
from math import isqrt
import sys,json
from pathlib import Path
z=(0,0)
def N(t):return t[0]*t[0]+2*t[1]*t[1]
def mul(s,t):
 a,b=s;c,d=t
 return a*c-2*b*d,a*d+b*c
def co(t):return t[0],-t[1]
def aplus(s,t):return s[0]+t[0],s[1]+t[1]
def res(a):
 return list(product(range(-(a//2),a-(a//2)),repeat=2))
def upper(n,d):
 if n==2:return isqrt(4*d)
 # Exact gamma_6=2/3^(1/6) and gamma_8=2
 if n==3:
  q=1
  while 3*(q+1)**6<=512*d*d:q+=1
  return q
 if n==4:
  q=1
  while (q+1)**4<=64*d:q+=1
  return q
 raise ValueError(n)
@lru_cache(None)
def enum(n,d):
 if n==1:return ((((d,0),),),)
 forms=[]
 for l in range(1,upper(n,d)+1):
  S=enum(n-1,d*l**(n-2))
  V=res(l)
  bucket={t:[v for v in V if (t+N(v))%l==0] for t in range(l)}
  for H in S:
   for R in product(*(bucket[H[i][i][0]%l] for i in range(n-1))):
    B=[]
    for i in range(n-1):
     row=[]
     for j in range(n-1):
      u,v=aplus(H[i][j],mul(co(R[i]),R[j]))
      if u%l or v%l:break
      row.append((u//l,v//l))
     else:
      B.append(tuple(row));continue
     break
    else:
     forms.append((((l,0),*R),*( (co(r),*row) for r,row in zip(R,B))))
 return tuple(forms)
if __name__=='__main__':
 for d in map(int,sys.argv[1:]):
  rows=enum(4,d)
  print('rank 4 determinant',d,'matrices',len(rows),'first vector lengths',dict(Counter(H[0][0][0] for H in rows)),flush=True)
  if len(rows)<100000:Path(f'hermitian-89-d{d}.json').write_text(json.dumps(rows)+'\n')
