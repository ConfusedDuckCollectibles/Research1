"""Burnside expectations for every individual canonical chart interval."""
from data89 import p
from itertools import product
from countorbits import rank
from collections import defaultdict
from pathlib import Path
def image(m,v,off):
    return tuple(sum(m[i+off][j+off]*v[j] for j in range(3))%p for i in range(3))
def scale(v):
    for t in v:
        if t:return pow(t,-1,p)
    raise ValueError
def fix(m,s,off):
    return 3-rank([[m[i+off][j+off]*s-int(i==j) for j in range(3)] for i in range(3)])
def proj_fixed(m,off):
    return sum((p**fix(m,s,off)-1)//(p-1) for s in range(1,p))
def counts(G):
    A=[(0,0,0)]
    A.extend(v for v in product(range(p),repeat=3) if next((x for x in v if x),0)==1)
    assert len(A)==8012
    N=[sum(proj_fixed(g,3) for g in G)//len(G)]
    for v in A[1:]:
        fixed=0;n=0
        for g in G:
            r=image(g,v,0);s=scale(r);rn=tuple(x*s%p for x in r)
            if rn<v:break
            if rn==v:
                fixed+=p**fix(g,s,3);n+=1
        else:
            assert n and fixed%n==0
            N.append(fixed//n)
            continue
        N.append(0)
    return N
if __name__=='__main__':
 import sys
 for f in sys.argv[1:]:
  with open(f) as s:
   n=int(s.readline())
   G=[[tuple(map(int,s.readline().split())) for j in range(6)] for i in range(n)]
  v=counts(G)
  print(f,sum(v),[sum(v[k:k+1000]) for k in range(0,len(v),1000)])
