from itertools import product
from pilot import *
from collections import Counter
from random import Random
from functools import reduce
from operator import xor
q=[0]*16
for b in B:q[b>>4]=b
P={tuple((b&d).bit_count()%2 for b in q):d for d in range(256)}
assert len(P)==256
def extend(validbasis,i):
    if i==0:
        yield validbasis
    else:
        for x in range(1,16):
            if x not in validbasis:
                yield from extend(validbasis+[y^x for y in validbasis],i-1)
gens=[]
for p in extend([0],4):
    try:g=[P[tuple(q[p[x]]>>k&1 for x in range(16))] for k in range(8)]
    except KeyError:continue
    gens.append(g)
assert len(gens)==192
R=Random(855432)
gens=R.sample(gens,7)
for a in [1,2,4,8]:
    gens.append([P[tuple((q[x^a]^q[a])>>k&1 for x in range(16))] for k in range(8)])
def perm(g):
    p=[reduce(xor,[g[k] for k in range(8) if x>>k&1],0) for x in range(256)]
    assert len(set(p))==256
    tables=[]
    for off in range(0,256,8):
        t=[0]*256
        for i in range(1,256):
            a=i&-i
            t[i]=t[i^a] | 1<<p[off+a.bit_length()-1]
        tables.append(t)
    return tables
T=[perm(g) for g in gens]
def transf(m,t):
    val=0
    for tbl,i in zip(t,m.to_bytes(32,'little')):
        val|=tbl[i]
    return val
D={}
for l in open('allcovers.txt'):
    p=set(map(int,l.split()))
    m=sum((1<<i) for i,x in enumerate(w(p,256)) if not x)
    D[m]=p
assert len(D)==1788
assert all(transf(m,t) in D for m in D for t in T)
M=[]
for x in sorted(D,key=int.bit_count):
    if not any(x&y==y for y in M): M.append(x)
print('minimal masks:',len(M),flush=True)
assert all(transf(m,t) in M for m in M for t in T)
def quotient(masks):
    seen=set();reps=[]
    for m in masks:
        if m in seen: continue
        seen.add(m);queue=[m]
        for a in queue:
            for t in T:
                b=transf(a,t)
                if b not in seen:seen.add(b);queue.append(b)
        reps.append((m,len(queue)))
    return reps,len(seen)
def gen():
    reps,ne=quotient(M)
    print('level 1:',len(reps),ne,flush=True)
    A={v:(v,) for v,_ in reps}
    for level in (2,3,4):
        poss={x&y:l+(y,) for x,l in A.items() for y in M}
        print('level',level,'unquotiented:',len(poss),flush=True)
        if level==4:
            seen=0
            for x in sorted(poss,key=int.bit_count):
                q,v=clique([a for a in range(1,256) if x>>a&1],256,16,20000)
                seen+=1
                if not q:
                    print('potential common failure',seen,x.bit_count(),v,flush=True)
                    import json
                    json.dump([sorted(D[y]) for y in poss[x]],open('orbit4-failure.json','w'))
                    return
                if seen%5000==0:print('level 4 checked',seen,flush=True)
            print('all level 4 common-positive',seen,flush=True)
            return
        reps,ne=quotient(poss)
        print('level',level,'orbits',len(reps),'active masks',ne,flush=True)
        # Retaining only masks for which there is no known strictly
        # smaller representative is safe, but not essential.
        A={x:poss[x] for x,n in reps}
if __name__=='__main__': gen()
