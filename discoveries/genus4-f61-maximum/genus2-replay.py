from pathlib import Path
from itertools import product
from sympy import Poly
from sympy.abc import x
from collections import Counter
q=61
fields=[list(product(range(q),range(n))) for n in (1,q)]
def mul(u,v):
 a,b=u;c,d=v
 return ((a*c+2*b*d)%q,(a*d+b*c)%q)
for line in Path('genus2-dedup.out').read_text().splitlines():
 if not line.startswith('rep '):continue
 a=list(map(int,line.split()[1:8]))
 f=Poly(sum(c*x**i for i,c in enumerate(a)),x,modulus=q)
 assert f.gcd(f.diff()).degree()==0
 expect=list(map(int,line.split()[9:11]))
 counts=[]
 for K in fields:
  squares=Counter(mul(y,y) for y in K)
  N=1 if a[6]==0 else squares[(a[6],0)]
  for X in K:
   A=(0,0)
   for c in a[::-1]:
    u,v=mul(A,X);A=((u+c)%q,v)
   N+=squares[A]
  counts.append(N)
 assert counts==expect
 print(a,'direct counts',counts)
