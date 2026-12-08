from pilot import *
import json,itertools
from collections import Counter
from functools import reduce
from operator import xor
def stats(E):
    S=Counter(x^y for x,y in combinations(E,2))
    m=[[S[x^y] for y in E] for x in E]
    inv=[tuple(sorted(s)) for s in m]
    p=[[tuple(sorted((m[i][k],m[j][k]) for k in range(16))) for j in range(16)] for i in range(16)]
    return inv,m,p
def equiv(B,C):
    I,m,p=stats(B);J,n,t=stats(C)
    if sorted(I)!=sorted(J):return 'none',0
    U=[{j for j in range(16) if I[i]==J[j]} for i in range(16)]
    visits=0
    def red(d,P):
        a=0
        while d:
            i=d.bit_length()
            if i not in P:return d,a
            e,v=P[i];d^=e;a^=v
        return d,a
    def dfs(D,P,Q,cand):
        nonlocal visits
        visits+=1
        if visits>250000:return 'capped'
        if len(D)==16:return D
        i=min(cand,key=lambda j:(len(cand[j]),red(B[j]|256,P)[0]!=0))
        d,b=red(B[i]|256,P)
        S=cand[i]
        if not d:S={j for j in S if (C[j]|256)==b}
        for j in sorted(S):
            pp,qq=P,Q
            if d:
                u,v=red(C[j]|256,Q)
                if not u:continue
                pp={**P,d.bit_length():(d,(C[j]|256)^b)}
                qq={**Q,u.bit_length():(u,v)}
            R={}
            for k in cand:
                if k==i:continue
                R[k]={l for l in cand[k] if l!=j and m[i][k]==n[j][l] and p[i][k]==t[j][l]}
                if not R[k]:break
            else:
                f=dfs({**D,i:j},pp,qq,R)
                if f:return f
    a=dfs({}, {}, {}, dict(enumerate(U)))
    return a or 'none',visits
def rank(U):
    P={}
    for u in U:
        while u:
            n=u.bit_length()
            if n not in P:P[n]=u;break
            u^=P[n]
    return len(P)
mono=[a for r in (2,3) for a in range(1,16) if a.bit_count()==r]
tv=[sum(1<<i for i,a in enumerate(mono) if x&a==a) for x in range(16)]
RB=rank(x|256 for x in B)
assert RB==9
failed=0
for j,l in enumerate(open('cubic-four-bad.txt')):
    row=list(map(int,l.split())); assert len(row)==4
    C=[x|sum((((m&c).bit_count()&1)<<(4+i)) for i,c in enumerate(row)) for x,m in enumerate(tv)]
    ans,n=equiv(B,C)
    if isinstance(ans,dict):
        assert rank(c|256 for c in C)==RB
        assert rank((B[i]|256)|((C[ans[i]]|256)<<9) for i in range(16))==RB
        print(j,'affine',n,*[ans[i] for i in range(16)],flush=True)
    else:
        print(j,ans,n,*row,flush=True);failed+=1
print('affine-class check total',j+1,'unmatched',failed,flush=True)
