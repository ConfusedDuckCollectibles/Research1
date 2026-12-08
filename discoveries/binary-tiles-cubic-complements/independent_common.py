from collections import Counter
from itertools import combinations, product
from pathlib import Path

F=range(1024)
A,B=[set(map(int,Path(s+'.txt').read_text().split())) for s in ('E','T')]
assert len(A)==len(B)==32
assert all(v==1 for v in Counter(a^b for a,b in product(A,B)).values())
assert len({a^b for a,b in product(A,B)})==1024
def span(vs):
    s={0}
    for v in vs:s|={v^w for w in s}
    return s
def dims_and_sections(X):
    a=min(X)
    assert len(span(a^x for x in X))==1024
    assert all({x^d for x in X}!=X for d in F if d)
    maxocc=0
    for p,*q in combinations(sorted(X),5):
        S=span(p^x for x in q)
        if len(S)==16:maxocc=max(maxocc,sum(p^x in X for x in S))
    assert maxocc==9

for X, gen in ((A,[3,4,16,104,288]), (B,[1,2,32,192,768])):
    dims_and_sections(X)
    H=span(gen)
    assert len(H)==32 and len({a^v for a,v in product(X,H)})==1024
    spectra={x for x in F if all((x&v).bit_count()%2==0 for v in H)}
    assert len(spectra)==32
    for i,j in combinations(spectra,2):
        assert sum(1-2*(((i^j)&x).bit_count()%2) for x in X)==0

bad={x^y for X in (A,B) for x,y in product(X,X)}
H=span([4,16,138,320])
assert len(H)==16
assert all(x^y not in bad for x,y in combinations(H,2))
V=set(F)-bad
assert len(V)==466
# Independent fixed-tier bit logic: disjoint greedy independent classes are
# assembled and subtracted in color order, with a degree-based vertex order
# rather than the C++ exact maximum-search's numeric order.
vertices=sorted(V,key=lambda x:(sum(x^y not in bad for y in V),x))
adj=[sum(1<<j for j,y in enumerate(vertices) if x^y not in bad) for x in vertices]
def select(mask):
    return (mask & -mask).bit_length()-1
def color_upper(P):
    k=0
    while P:
        k+=1
        R=P
        while R:
            v=select(R)
            P^=1<<v
            R&=~((1<<v)|adj[v])
    return k
nodes=0
def exists(P,k):
    global nodes
    nodes+=1
    while P.bit_count()>=k:
        if k<=1:return True
        if color_upper(P)<k:return False
        v=P.bit_length()-1
        P^=1<<v
        if exists(P&adj[v],k-1):return True
    return False
assert not exists((1<<len(V))-1,16) # plus the origin would be 17
print(f"Both factors spectral, full-rank, aperiodic, four-flat maximum 9; common packing maximum 16 (independent decision, {nodes} nodes).")
