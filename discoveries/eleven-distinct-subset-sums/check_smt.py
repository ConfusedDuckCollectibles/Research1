"""Second finite replay, with independent bitset Harper profiles and Z3."""
import json
from itertools import product
from math import comb
from z3 import Int, Solver, And, Or, Not, Implies, unsat, sat

def profile(m):
    def key(a):
        rev=sum(((a>>j)&1)<<(m-1-j) for j in range(m))
        return a.bit_count(),-rev
    b=0
    out=[0]
    for a in sorted(range(2**m),key=key):
        b |= (1<<a) | sum(1<<(a^(1<<i)) for i in range(m))
        out.append(b.bit_count())
    return out

with open('certificate.json') as f:
    cert = json.load(f)
F=[profile(m) for m in range(12)]
H=max(j-i for i,j in enumerate(F[11]))
assert H==526 and H==sum(comb(i,i//2) for i in range(11))
K=[k for k,u in enumerate(F[11]) if u-k==H]
assert len(K)==32 and K[:5]==[674,675,677,678,684]
pairs=set()
A={}
for k in K:
    C=[c for c in range(k//2,-1,-1) if F[10][c]<=k-c and F[10][k-c]<=H+c]
    c,=C
    A[k]=c
    a=k-c
    e=int(k-1 in K)
    u2=[(t0,t1,t2,t3) for t1 in range(min(a,c+1),0,-1)
        for t2,t3,t0 in [(t1-e,c-t1+e,a-t1)]
        if 0<=t3<=min(t1,t2) and max(t1,t2)<=t0<=512
        and F[9][t0]<=c+H-t0<=512 and F[9][t1]<=t0 and F[9][t3]<=t1]
    (t0,t1,t2,t3),=u2
    if not e: assert F[9][t1+1]==t0
    L=[]
    for p in range(t0,0,-1):
        j=t0-p # j = d+1
        r=t2-j+1
        l=t3-r
        u=c+H-2*p-j
        if 0<=l<=r<=j-1<=p<=u<=256 and F[8][l]<=r and F[8][r]<=j and F[8][j]<=p and F[8][p]<=u:
            L.append((p,j,r,l,u))
    (p,j,r,l,u),=L
    if k==678: assert (p,j,r,l)==(192,115,44,10)
    if k==684: assert (p,j,r,l)==(193,116,45,10)
    assert F[8][j]==p and F[8][p]==u
    if k in {674,677,709,712,719}:
        assert j=={674:114,677:115,709:120,712:121,719:122}[k]
    pairs.update(((p,u),(j,p)))
assert A[677]-A[675]==1
for m in (8,7,6):
    spec=cert[str(m)]
    assert sorted(pairs)==[tuple(z) for z in spec['parent']]
    R={i for p in pairs for i in p}
    R|={i-1 for i,j in pairs}
    R|={2**m-i for i in list(R)}
    rs=sorted(R)
    half=2**(m-1)
    s=Solver()
    v={i:Int(f'c{i}') for i in R}
    rng={i:range(max(0,i-half),min(half,i//2)+1) for i in R}
    for i in rs:
        s.add(v[i]>=rng[i].start,v[i]<rng[i].stop)
        s.add(v[i]-v[2**m-i]==i-half)
    for i,j in zip(rs,rs[1:]):
        s.add(v[i]<=v[j],v[j]-v[i]<=j-i)
    f=F[m-1]
    targets={tuple(p) for p in spec['child']}
    witnesses={p:[] for p in targets}
    for i,j in sorted(pairs):
        s.add(Or(*(And(v[i]==a, v[j]>=max(i-a,f[a]),v[j]<=j-f[i-a])
                   for a in rng[i])))
        if (i-1,j) in pairs: s.add(v[i]==v[i-1]+1)
        for a in rng[i]:
            lo=max(i-a,f[a])
            hi=j-f[i-a]
            if lo>hi: continue
            if (i-a,f[i-a]) in targets and hi in rng[j]:
                witnesses[(i-a,f[i-a])].append(And(v[i]==a,v[j]==hi))
            if (a,f[a]) in targets and lo==f[a] and lo in rng[j]:
                witnesses[(a,f[a])].append(And(v[i]==a,v[j]==lo))
    assert s.check()==sat
    must=[v[int(i)]==c for i,c in spec['counts'].items()]
    must.extend(Or(*ws) for ws in witnesses.values())
    s.push()
    s.add(Not(And(*must)))
    assert s.check()==unsat
    print(f'Q{m}: no violating count profile for {len(must)} forced conditions')
    s.pop()
    pairs=targets
assert {(8,21),(9,22),(21,30),(22,30)}<=pairs
assert 525+526-517-524==10
print('Second finite replay passed.')
