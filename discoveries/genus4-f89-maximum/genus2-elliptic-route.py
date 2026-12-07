"""Short-map census for trace -18 squared over F89, for genus-two bases."""
from itertools import product
from collections import Counter
from math import isqrt
import runpy
A=runpy.run_path('hermitian89-enum.py');enum,N=A['enum'],A['N']
for r in (1,2):
 d=2**(2-r);count=Counter();matrix=0
 for H in enum(2,d):
  a,b=H[0][0][0],H[1][1][0]
  u,v=H[0][1]
  A=[(H[0][i][0]&1)|((H[1][i][0]&1)<<1) for i in range(2)]
  B=lambda cols,k:(cols[0] if k&1 else 0)^(cols[1] if k&2 else 0)
  im=sorted({B(A,i) for i in range(4)})
  if len(im)!=1<<r:continue
  graphs=[C for C in product(im,repeat=2) if (C[0]>>1^C[1]^v)&1==0]
  if not graphs:continue
  matrix+=1
  shell=lambda x:[(i,j) for i,j in product(range(-isqrt(x),isqrt(x)+1),range(-isqrt(x//2),isqrt(x//2)+1)) if i*i+2*j*j<=x]
  V=[]
  for (s,t),(x,y) in product(shell(4*b//d),shell(4*a//d)):
   q=a*(s*s+2*t*t)+b*(x*x+2*y*y)+2*((s*u+2*t*v)*x-2*(s*v-t*u)*y)
   if 1<=q<=4:V.append((q,(s&1)|((x&1)<<1),(t&1)|((y&1)<<1)))
  for C in graphs:
   ds=[]
   for q,x,y in V:
    raw=B(C,x)==B(A,y)
    if raw and q<=2:ds.append(q)
    if q<=2 and B(C,x)==B(A,x^y):ds.append(q)
    if raw and B(A,x)==0 and q in (2,4):ds.append(q//2)
   count[min(ds,default=99)]+=1
 print(r,matrix,dict(count),flush=True)
