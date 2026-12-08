from pathlib import Path
from itertools import combinations
from collections import defaultdict
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
import json,sys
def geom(K):
    V={}
    for x in K:
        while x:
            j=x.bit_length()-1
            if j not in V:V[j]=x;break
            x^=V[j]
    assert len(V)==6
    F=[j for j in range(15) if j not in V]
    def project(x):
        for j in sorted(V,reverse=True):
            if x>>j&1:x^=V[j]
        return sum(((x>>j)&1)<<i for i,j in enumerate(F))
    return [0]+[project(1<<i) for i in range(15)]
def direct(coordinates):
    # signs indexed independently of XOR butterflies:
    # for each point x, bit j holds whether its character at j is -1.
    masks=[]
    for j in range(512):
        masks.append(sum((1<<k) for k,x in enumerate(coordinates) if (x&j).bit_count()%2))
    return sum((1<<j) for j,u in enumerate(masks) if u.bit_count()==16)
def alternate(coordinates):
    a=[int(i in coordinates) for i in range(512)]
    h=256
    while h:
        for j in range(0,512,h*2):
            for i in range(j,j+h):
                x,y=a[i],a[i+h];a[i],a[i+h]=x+y,x-y
        h//=2
    return sum(1<<i for i,d in enumerate(a) if not d)
def vf(k):
    J=json.load(open('classes.json'))[k];B=geom(J['K'])
    assert len(set(B))==16
    E=[]
    for l in open(f'cover9-{k}.txt'):
        v=list(map(int,l.split()))
        assert len(set(v))==32 and len({a^b for a in v for b in B})==512
        E.append(v)
    
    for v in E[:20]:assert direct(v)==alternate(v)
    seen={alternate(set(v)) for v in E};assert len(seen)==len(E)
    F=sorted([int(l.strip(),16) for l in open(f'{k}.masks')],key=int.bit_count)
    assert set(F)<=seen
    # Bitset incidence permits independent verification of all order relations.
    N=(1<<len(F))-1
    incidence=[0]*512
    for i,m in enumerate(F):
        while m:
            b=m&-m;m^=b;incidence[b.bit_length()-1]|=1<<i
    def any_subset(m):
        u=N;universe=((1<<512)-1)^m
        while universe and u:
            b=universe&-universe;universe^=b;u&=~incidence[b.bit_length()-1]
        return u
    assert all(any_subset(m) for m in seen)
    cert=Path(f'{k}-cert.txt')
    hit=defaultdict(int);cache={}
    for l in cert.read_text().splitlines():
        i,j,*K=map(int,l.split())
        assert len(K)==len(set(K))==32 and all(0<=x<512 for x in K)
        d=sum(1<<q for q in {a^b for a,b in combinations(K,2)})
        assert d&F[i]&F[j]==d
        if d not in cache:
            z=N;m=d
            while m and z:
                b=m&-m;m^=b;z&=incidence[b.bit_length()-1]
            cache[d]=z
        hit[i]|=cache[d]
    assert all((hit[i]|((1<<i)-1))==N for i in range(len(F)))
    print(k,'verified',len(seen),len(F),len(cache),sha256(cert.read_bytes()).hexdigest(),flush=True)

with ThreadPoolExecutor(max_workers=3) as P:
 for _ in P.map(vf,map(int,sys.argv[1:])): pass
