"""Solver-free verification of one 154-bound transcript shard."""
"""Produce or verify the exact Nine Real Subset Sums lower-bound transcript.

The verify mode uses NumPy for integer-array operations and never imports SciPy.
See the accompanying proof for the analytic inputs and exhaustiveness argument.
"""
from collections import Counter
from functools import lru_cache
import time
n=8; N=1<<n; universe=(1<<N)-1
cost=[n-m.bit_length() if m else n+1 for m in range(N)]
SUF=[tuple((m>>t).bit_count() for t in range(n)) for m in range(N)]
down=[sum(1<<p for p in range(N) if all(u<=v for u,v in zip(SUF[p],SUF[m]))) for m in range(N)]
up=[sum(1<<p for p in range(N) if down[p]>>m&1) for m in range(N)]
bycost=[sum(1<<m for m in range(N) if cost[m]==c) for c in range(n+2)]
priority=sorted(range(N),key=lambda m: min(down[m].bit_count(),up[m].bit_count()), reverse=True)
counts=Counter()
def indices(M):
    while M:
        b=M&-M; M^=b
        yield b.bit_length()-1
def cost_of(M):
    return sum(c*(M & bucket).bit_count() for c,bucket in enumerate(bycost))
def F(d):
    order=sorted(range(1<<d),key=lambda m:(m.bit_count(),tuple(i for i in range(d) if m>>i&1)))
    seen=set(); vals=[0]
    for m in order:
        seen.add(m); seen.update(m^(1<<i) for i in range(d))
        vals.append(len(seen))
    return vals
F8=F(8);F9=F(9)
K=[k for k in range(513) if F9[k]-k==148]
@lru_cache(None)
def solve(target,bound,allowed=universe):
    ans=[]
    def go(r,selected,n_taken,value):
        need=target-n_taken
        if need<0 or need>r.bit_count() or value>bound:
            return
        if need==0 or need==r.bit_count():
            if need: selected|=r
            assert all(down[m]&~selected==0 for m in indices(selected))
            v=cost_of(selected)
            if v<=bound:
                ans.append((selected,v))
            return
        left=need-(r & bycost[0]).bit_count()
        lower=0
        for c in range(1,n+2):
            if left<=0: break
            taken=min(left,(r&bycost[c]).bit_count())
            left-=taken
            lower+=taken*c
        if value+lower>bound:
            return
        p=next(m for m in priority if r>>m&1)
        incl=r & down[p]
        excl=r & up[p]
        go(r^incl,selected|incl,n_taken+incl.bit_count(),value+cost_of(incl))
        go(r^excl,selected,n_taken,value)
    assert all(down[m]&~allowed==0 for m in indices(allowed))
    go(allowed,0,0,0)
    return tuple(ans)
BALL=[(1<<m)+sum(1<<(m^(1<<i)) for i in range(8)) for m in range(256)]
def hood(M):
    result=0
    for m in indices(M):
        result |= BALL[m]
    return result
def core(A):
    return sum(1<<m for m in indices(A) if BALL[m]&~A==0)
def closure(A):
    return sum(1<<m for m in indices(A) if down[m]&~A==0)
def base_states(k):
    ans=[]
    for c in range(k//2+1):
        a=k-c
        if F8[a]>c+152 or F8[c]>a: continue
        for A,v in solve(a,c+152):
            assert v==hood(A).bit_count()
            safe=core(A)
            # If non-down-set, discard every mask whose predecessors leave the core.
            safe=closure(safe)
            for C,costC in solve(c,a,safe):
                assert hood(C)&~A==0
                ans.append((c,A,C,v))
    return ans


def reflected(mask,n):
    full=(1<<n)-1
    return full^int(format(mask,'0%db'%n)[::-1],2)

@lru_cache(None)
def extensions(ideal, count):
    if not count:
        return (ideal,)
    return tuple(sorted({
        larger
        for m in indices(universe ^ ideal)
        if (down[m] & ~ideal) == 1 << m
        for larger in extensions(ideal | (1 << m), count - 1)
    }))

def catalog(k):
    states = set()
    for c,A,C,v in base_states(k):
        slack=v-c-148
        assert slack in (0,1,2,3,4)
        P=A|(C<<256)
        U=hood(A)
        assert U.bit_count()==v
        for e in range(slack,5):
            for V in extensions(U,e-slack):
                states.add((P,V,A,C,e,slack,U^V))
    return sorted(states)

def nesting(left,right):
    if left.bit_count()>right.bit_count():
        return right&~left==0
    return left&~right==0

def coherent(words):
    words=sorted(set(words),key=int.bit_count)
    return all(x&~y==0 for x,y in zip(words,words[1:]))

def entries(k,state):
    P,U,A,C,e,d,H=state
    PP=U|(A<<256)
    assert P.bit_count()==k and PP.bit_count()==k+148+e
    full = (P,PP)
    base = (U,A,C)
    return (full+tuple(reflected(M,512) for M in full),base+tuple(reflected(M,256) for M in base))

def compatible(a,b):
    return all(coherent(x+y) for x,y in zip(a,b))


import numpy as np
D=9; NN=1<<D; U9=(1<<NN)-1
suf9=[tuple((m>>t).bit_count() for t in range(D)) for m in range(NN)]
down9=[sum(1<<m for m in range(NN) if all(u<=v for u,v in zip(suf9[m],suf9[t]))) for t in range(NN)]
up9=[sum(1<<m for m in range(NN) if down9[m]>>t&1) for t in range(NN)]
bit9=[tuple((m>>t)&1 for t in range(D)) for m in range(NN)]

@lru_cache(None)
def boundaries(mask):
    assert all(down9[m]&~mask==0 for m in indices(mask))
    maxim=tuple(m for m in indices(mask) if (mask & up9[m]) == 1<<m)
    minim=tuple(m for m in indices(U9^mask) if (down9[m]&~mask) == 1<<m)
    return maxim,minim

def rowdelta(a,b):
    return tuple(y-x for x,y in zip(bit9[a],bit9[b]))


def add_rank9(words):
    return tuple(words)+tuple(reflected(w,NN) for w in words)

def base_linear():
    rows={(1,)+(0,)*8:1,(0,)*8+(1,):153,(0,)*8+(-1,):-154}
    for i, lower in enumerate((1,2,4,7,13,24,44,84)):
        rows[tuple(1 if j==i else 0 for j in range(9))]=lower
    for i in range(8):
        row=[0]*9
        row[i]=-1
        row[i+1]=1
        rows[tuple(row)]=1
    return rows

def endpoint_candidates(st):
    P,U,A,C,e,d,H=st
    PP=U|(A<<256)
    ma, mb=map(lambda X:boundaries(X)[0],(P,PP))
    mb=set(mb)
    for m in ma:
        if m<256:
            if m+256 in mb:
                yield (P,PP,P^(1<<m),PP^(1<<(m+256))),m
        elif e == 4:
            # Only the bit-9 edge from rank k could reach rank k+152.
            # When m uses bit 9, that last mask must be outside N(P).
            for last in indices(H):
                if last in mb:
                    yield (P,PP,P^(1<<m),PP^(1<<last)),m
        else:
            yield (P,PP,P^(1<<m)),m

coords=np.array(bit9,dtype=np.int64)
rpower=3**np.arange(9,dtype=np.int64)
offset=(3**9-1)//2
row_codes=(coords[None,:,:]-coords[:,None,:])@rpower+offset
all_rows=np.empty((3**9,9),dtype=np.int64)
for v in range(3**9):
    w=v
    for i in range(9):all_rows[v,i]=w%3-1;w//=3
objective=np.array((0,)*8+(1,))
baseA=base_linear()

universal_lower=np.zeros(3**9,dtype=np.int64)
for y in range(NN):
    for x in indices(down9[y]):
        if x!=y:
            i=int(row_codes[x,y])
            universal_lower[i]=max(universal_lower[i],(up9[x]&down9[y]).bit_count()-1)
for row,b in baseA.items():
    index=int(np.array(row)@rpower)+offset
    if b>0:universal_lower[index]=max(universal_lower[index],b)
def packrows(words,tight=(),add_upper=False):
    data=[0]+sorted(set(words),key=int.bit_count)+[U9]
    lo=np.empty(NN,dtype=np.int16); hi=lo.copy()
    exact={}
    for A,B in zip(data,data[1:]):
        band=B^A
        a,b=A.bit_count(),B.bit_count()
        for u in indices(band):
            lo[u]=a+(down9[u]&band).bit_count()
            hi[u]=b+1-(up9[u]&band).bit_count()
            if lo[u]==hi[u]:exact[lo[u]]=u
    rank_lower=lo[None,:]-hi[:,None]
    rank=universal_lower.copy()
    np.maximum.at(rank,row_codes.ravel(),rank_lower.ravel())
    if add_upper:
        for k,l in tight:
            for r in range(k,l):
                if r in exact and r+1 in exact:
                    i=int(row_codes[exact[r+1],exact[r]])
                    rank[i]=max(rank[i],-2) if rank[i]!=0 else -2
    mask=rank!=0
    return all_rows[mask],rank[mask]


def rank_bounds(words):
    data=[0]+sorted(set(words),key=int.bit_count)+[U9]
    lo=np.empty(NN,dtype=np.int16)
    hi=lo.copy()
    exact={}
    for A,B in zip(data,data[1:]):
        band=B^A
        a,b=A.bit_count(),B.bit_count()
        for u in indices(band):
            lo[u]=a+(down9[u]&band).bit_count()
            hi[u]=b+1-(up9[u]&band).bit_count()
            if lo[u]==hi[u]:exact[lo[u]]=u
    return lo,hi,exact

expanded_rows=np.vstack((
    all_rows[:3**8].copy(),
    all_rows,
    all_rows[-3**8:].copy()
))
expanded_rows[:3**8,8]=-2
expanded_rows[-3**8:,8]=2
e9step=3**8
codes=row_codes+e9step
zero=offset+e9step
missing=-2000
flip=expanded_rows.shape[0]-1
# Precompute raw ternary rows and map ranks as signed lower bounds.
from cut_config import CUTS
cubeEdges=[]
for d in range(1,10):
    bit=1<<(d-1)
    a=np.array([u for u in range(NN) if u&bit==0],dtype=np.int16)
    g=d+143
    upTable=np.array([min(512,min((max(k+h-1,r+g) for k,h in CUTS if k>=r),default=512))
                      for r in range(513)],dtype=np.int16)
    loTable=np.array([max(1,max((min(k+1,r-g) for k,h in CUTS if k+h<=r),default=1))
                      for r in range(513)],dtype=np.int16)
    cubeEdges.append((a,a|bit,upTable,loTable))

def extpack(words, slabs):
    lo,hi,exact=rank_bounds(words)
    rhs=np.full(len(expanded_rows),missing,dtype=np.int16)
    edge_graph=[]
    for k,L,m,P in slabs:
        PP0=next(w for w in words if w.bit_count()==k)
        src=np.fromiter(indices(PP0),int)
        for d in range(1,10):
            bit=1<<(d-1)
            u=src[src&bit==0]
            edge_graph.append((k,d+143,u,u|bit))
    while True:
        before_lo=lo.copy()
        before_hi=hi.copy()
        for a,b,upTable,loTable in cubeEdges:
            hi[b]=np.minimum(hi[b],upTable[hi[a]])
            lo[a]=np.maximum(lo[a],loTable[lo[b]])
        for k,g,a,b in edge_graph:
            np.minimum.at(hi,b,np.maximum(k+147,hi[a]+g))
            selected=lo[b]>=k+148
            np.maximum.at(lo,a[selected],lo[b[selected]]-g)
        if np.any(lo>hi):
            rhs[zero]=1
            return expanded_rows[:1],rhs[:1],rhs
        if np.array_equal(before_lo,lo) and np.array_equal(before_hi,hi):break
    exact_indices=np.flatnonzero(lo==hi)
    if len(np.unique(lo[exact_indices]))!=len(exact_indices):
        rhs[zero]=1
        return expanded_rows[:1],rhs[:1],rhs
    exact={lo[u]:u for u in exact_indices}
    rhs[e9step:-e9step]=np.where(universal_lower>0,universal_lower,missing)
    rank_lower=lo[None,:]-hi[:,None]
    pos=rank_lower>0
    np.maximum.at(rhs,codes[pos],rank_lower[pos])
    for k,L,m,P in slabs:
        support=np.fromiter(indices(P),int)
        outside=np.fromiter(indices(U9^P),int)
        np.maximum.at(rhs,codes[support,m]+e9step,L-hi[support])
        np.maximum.at(rhs,codes[m,outside]-e9step,lo[outside]-L-1)
        # The cap applies to the whole rank window even when the start uses bit 9.
        max_gap=154-(L-k)
        for r in range(k,L):
            if r in exact and r+1 in exact:
                i=codes[exact[r+1],exact[r]]
                rhs[i]=max(rhs[i],-max_gap)
        early=np.flatnonzero(hi<=k+1)
        late=np.flatnonzero(lo>=L)
        wrap_codes=codes[early[:,None],late[None,:]]-e9step
        wrap_rhs=(k+1-hi[early,None])+(lo[None,late]-L)-max_gap
        np.maximum.at(rhs,wrap_codes.ravel(),wrap_rhs.ravel())
    chosen=rhs!=missing
    chosen[zero]=False
    return expanded_rows[chosen],rhs[chosen],rhs

def flatten(items):
    return tuple((u.bit_count(),u) for u in sorted(set(items),key=int.bit_count))
def match(X,Y):
    for a,x in X:
        for b,y in Y:
            if (x&y)!=(x if a<=b else y):
                return False
    return True
def structural():
    D=[]
    for k in K:
        L=[]
        for st in catalog(k):
            ent=entries(k,st)
            if not all(coherent(w) for w in ent):continue
            for seq,m in endpoint_candidates(st):
                words=add_rank9(seq)
                if coherent(words):
                    L.append((st,m,flatten(words),flatten(ent[1])))
        D.append(L)
    edges={}
    for a,X in enumerate(D):
        for b in range(a+1,len(D)):
            Y=D[b]
            A=[0]*len(X);B=[0]*len(Y)
            for i,x in enumerate(X):
                for j,y in enumerate(Y):
                    if match(x[2],y[2]) and match(x[3],y[3]):
                        A[i]|=1<<j;B[j]|=1<<i
            edges[a,b]=A;edges[b,a]=B
        print('relations',a,flush=True)
    def trim(dom):
        while True:
            changed=False
            for i,V in enumerate(dom):
                S=sum(1<<a for a in indices(V) if all(edges[i,j][a]&W for j,W in enumerate(dom) if i!=j))
                if not S:return False
                if S!=V:changed=True;dom[i]=S
            if not changed:return True
    live=[(1<<len(L))-1 for L in D]
    assert trim(live)
    print('trim',list(map(int.bit_count,live)),flush=True)
    print('post-compatible',sum(sum((edges[i,j][u]&live[j]).bit_count() for u in indices(live[i])) for i in range(len(D)) for j in range(i+1,len(D))),flush=True)
    return D,edges,live
D,E,live=structural()
def trim(dom):
    while True:
        changed=False
        for i,V in enumerate(dom):
            S=sum(1<<a for a in indices(V) if all(E[i,j][a]&W for j,W in enumerate(dom) if i!=j))
            if not S:return False
            if S!=V:changed=True;dom[i]=S
        if not changed:return True
def slabs_of(k,st,m):
    return ((k,k+148+st[4],m,st[1]|(st[2]<<256)),)
def flags(F):
    good=np.max(F+F[:,::-1],axis=1)<=0
    for c in (1,2):
        A=F[:,c*e9step:]
        good &= np.max(A+A[:,::-1],axis=1)<154*c
    return good
rhs=[]
for i,X in enumerate(D):
    table=np.full((len(X),len(expanded_rows)),missing,dtype=np.int16)
    for u in indices(live[i]):
        st,m,W,B=X[u]
        _,_,d=extpack(tuple(w for k,w in W),slabs_of(K[i],st,m))
        table[u]=d
        if not flags(d[None,:])[0] or d[zero+e9step]>=154:
            live[i]&=~(1<<u)
    rhs.append(table)
    print('local exact',K[i],live[i].bit_count(),flush=True)
assert trim(live)
print('after local',list(map(int.bit_count,live)),flush=True)
rejects=0
for i,X in enumerate(D):
    for j in range(i+1,len(D)):
        new=0
        for a in indices(live[i]):
            cand=list(indices(E[i,j][a]&live[j]))
            if not cand:continue
            F=np.maximum(rhs[i][a],rhs[j][cand])
            yes=flags(F)
            for d,keep in zip(cand,yes):
                if not keep:
                    E[i,j][a]&=~(1<<d);E[j,i][d]&=~(1<<a)
                    rejects+=1
                    new+=1
        assert trim(live)
    print('simple exact',K[i],rejects,list(map(int.bit_count,live)),flush=True)


from fractions import Fraction
from hashlib import sha256
import json
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Verification requires assertions.")
shard=tuple(map(int,sys.argv[2:4]))
assert len(shard)==2 and 0<=shard[0]<shard[1]
transcript=Path(sys.argv[1]).open("r",encoding="ascii",newline="\n")
witness_hash=sha256()
events=Counter()
zero_tuple=(0,)*9
target_tuple=(0,)*8+(1,)
def consume():
    line=transcript.readline()
    assert line.endswith("\n"), "Truncated transcript"
    witness_hash.update(line.encode("ascii"))
    result=json.loads(line)
    events[result[0]]+=1
    return result
def record(*expected):
    actual=consume()
    assert actual==json.loads(json.dumps(expected)),(expected,actual)
def check_dual(event,dense,kind):
    assert len(event)==4 and event[0]=="dual" and event[1]==kind
    target=tuple(event[2])
    assert target in (zero_tuple,target_tuple)
    witness=event[3]
    assert witness
    lhs=[Fraction(0) for _ in range(9)]
    rhs=Fraction(0)
    for r,b,c in witness:
        assert len(r)==9 and all(type(z) is int and abs(z)<=1 for z in r[:8])
        assert type(r[-1]) is int and abs(r[-1])<=2 and type(b) is int
        index=zero+sum(int(p)*z for p,z in zip(rpower,r))
        assert dense[index]!=missing and dense[index]>=b, (kind,r,b,dense[index])
        w=Fraction(c)
        assert w>=0
        for j,z in enumerate(r):
            lhs[j]+=w*z
        rhs+=w*b
    assert tuple(lhs)==target
    assert rhs>0 if target==zero_tuple else rhs>=154
def logical_lp(dense,kind):
    event=consume()
    if event[0]=="keep":
        assert event==["keep",kind]
        return True
    check_dual(event,dense,kind)
    return None
def exact_lp(rows,b,kind):
    dense=np.full(len(expanded_rows),missing,dtype=np.int16)
    np.maximum.at(dense,zero+rows@rpower,b)
    return logical_lp(dense,kind)
def separate(rows,b,opt=None):
    assert opt
    dense=np.full(len(expanded_rows),missing,dtype=np.int16)
    np.maximum.at(dense,zero+rows@rpower,b)
    def walk(active,opt):
        Stats["sign nodes"]+=1
        if opt is None:
            opt=logical_lp(active,"signed")
            if opt is None:return
        event=consume()
        assert len(event)==2 and event[0]=="split"
        q=event[1]
        assert len(q)==9 and any(q)
        assert all(type(z) is int and abs(z)<=1 for z in q)
        offset_q=sum(int(p)*z for p,z in zip(rpower,q))
        assert offset_q
        for i in (zero+offset_q,zero-offset_q):
            newer=active.copy()
            newer[i]=max(newer[i],1)
            walk(newer,None)
    walk(dense,opt)
cnt=[0]*17
Stats=Counter()
limit=200000
def dfs(dom,depth=0,selected=()):
    cnt[depth]+=1
    if sum(cnt)%100==0:print(cnt,dict(Stats),flush=True)
    if sum(cnt)>limit:raise SystemExit(3)
    selected2=tuple((i,next(indices(V))) for i,V in enumerate(dom) if V.bit_count()==1)
    if len(selected2)>len(selected):
        W=tuple(w for i,a in selected2 for k,w in D[i][a][2])
        slabs=tuple(s for i,a in selected2 for s in slabs_of(K[i],D[i][a][0],D[i][a][1]))
        A,b,d=extpack(W,slabs)
        if d[zero+e9step]>=154 or not flags(d[None,:])[0]:
            Stats['global direct']+=1
            return
        res=exact_lp(A,b,"profile")
        if res is None:
            Stats['global LP']+=1
            return
    p=min((i for i,V in enumerate(dom) if V.bit_count()>1),key=lambda i:dom[i].bit_count(),default=None)
    if p is None:
        Stats['survived']+=1
        separate(A,b,res)
        return
    candidates=list(indices(dom[p]))
    if depth==0:
        print("ROOT domains",K[p],candidates,"shard",shard,flush=True)
        record("shard",shard,K[p],candidates)
        candidates=candidates[shard[0]:shard[1]]
    for q in candidates:
        if depth==0: record("root_begin",q)
        child=[V if j==p else V&E[p,j][q] for j,V in enumerate(dom)]
        child[p]=1<<q
        if all(child) and trim(child):dfs(child,depth+1,selected2)
        if depth==0:
            record("root_end",q)
            print("ROOT case finished",q,dict(Stats),flush=True)
dfs(live)
record("complete",cnt,dict(Stats))
assert not transcript.read(), "Trailing transcript data"
transcript.close()
print("EXACT REPLAY",shard,cnt,dict(Stats),dict(events),witness_hash.hexdigest(),flush=True)
