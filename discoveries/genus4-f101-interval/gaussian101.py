"""Exact integral O=Z[i] reduction; matrix overcounts (not Jacobians)."""
from functools import lru_cache
from itertools import product
from collections import Counter
from math import isqrt
import sys,json
from pathlib import Path
z=(0,0)
def N(t):return t[0]*t[0]+t[1]*t[1]
def mul(s,t):
 a,b=s;c,d=t
 return a*c-b*d,a*d+b*c
def co(t):return t[0],-t[1]
def aplus(s,t):return s[0]+t[0],s[1]+t[1]
def res(a):
 return list(product(range(-(a//2),a-(a//2)),repeat=2))
def upper(n,d):
 if n==2:return isqrt(2*d)
 # Exact gamma_6=2/3^(1/6) and gamma_8=2
 if n==3:
  q=1
  while 3*(q+1)**6<=64*d*d:q+=1
  return q
 if n==4:
  q=1
  while (q+1)**4<=16*d:q+=1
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
from sympy import Matrix,I
def count(n,d):
    c=Counter()
    for H in enum(n,d):
        M=Matrix([[a+b*I for a,b in row] for row in H])
        assert M.det().expand()==d
        inv=M.inv()
        # Cauchy coordinate bounds in the inverse form.
        ranges=[]
        for i in range(n):
            lim=isqrt(int(inv[i,i]))
            ranges.append(list(product(range(-lim,lim+1),repeat=2)))
        short=False
        for v in product(*ranges):
            if not any(v):
                continue
            u=Matrix([a+b*I for a,b in v])
            if (u.H*M*u)[0].expand()==1:
                short=True
                break
        rank2=0
        piv={}
        for row in H:
            mask=sum(((a+b)%2)<<i for i,(a,b) in enumerate(row))
            while mask:
                q=mask.bit_length()-1
                if q in piv: mask^=piv[q]
                else: piv[q]=mask;rank2+=1;break
        c[(short,rank2)]+=1
        if not short:
            print(n,d,rank2,H)
    print(n,d,c)
if __name__=='__main__':
    count(3,2)
