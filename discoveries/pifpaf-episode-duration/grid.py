"""Worst-case label reclassifications for every one to two unobserved long episodes."""
from functools import lru_cache
from fractions import Fraction as F
from math import comb
from collections import defaultdict
from itertools import product
L=(8,1,1,17,8,16,51)
R=(15,6,4,14,10,14,41)
T,C=102,104
N=T+C
@lru_cache(None)
def exact5(x,y):
    pool=[a+b for a,b in zip(x,y)]
    cuts=[];v=0;t=0
    for i in range(5):
        v+=x[i];t+=pool[i]
        cuts.append(F((N*v-T*t)**2,t*(N-t)))
    cutoff=max(cuts)
    p=[0]*(T+1);p[0]=1;k=0
    for i,m in enumerate(pool):
        q=[0]*(T+1);k+=m
        for u in range(max(0,T-(N-k)),min(T,k)+1):
            if i<5 and F((N*u-T*k)**2,k*(N-k))>=cutoff:continue
            q[u]=sum(p[u-j]*comb(m,j) for j in range(min(u,m)+1))
        p=q
    return F(comb(N,T)-p[T],comb(N,T))
def move(i,j,record):
    v=list(record)
    assert i!=j and v[i]>0
    v[i]-=1;v[j]+=1
    return tuple(v)
def t_step(S):
    return {move(src,dst,x) for x in S for src,dst in product(range(3,7),range(3)) if x[src]}
yes={L}
for m in range(3):
    ps=[(exact5(x,R),x) for x in yes]
    a,b=min(ps),max(ps)
    print(m,len(ps), 'exact five cutoff range:',float(a[0]),float(b[0]),'maximizer',b[1])
    if m==0:assert abs(float(a[0])-.024601094237801005)<1.e-12
    if m<2:yes=t_step(yes)
