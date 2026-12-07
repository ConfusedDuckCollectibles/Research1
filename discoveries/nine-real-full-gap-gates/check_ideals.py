"""Certify a heavy-slab connectivity criterion by enumerating endpoint ideals."""
from itertools import combinations,product
from functools import lru_cache
import sys
h=int(sys.argv[1]); threshold=(148+2**(8-h)-1)//(2**(8-h))
single=[1<<i for i in range(h)]
layers=[list(combinations(range(h),r)) for r in range(h+1)]
bits=lambda u:sum(1<<i for i in u)
mask=lambda v:sum(1<<bits(u) for u in v)
@lru_cache(None)
def all_ideals(l):
    X=layers[l]
    down=[sum(1<<n for n,q in enumerate(X) if all(a<=b for a,b in zip(q,p))) for p in X]
    up=[sum(1<<n for n,q in enumerate(X) if all(a<=b for a,b in zip(p,q))) for p in X]
    def choose(rest,prefix):
        if not rest:
            yield prefix
            return
        i=(rest&-rest).bit_length()-1
        yield from choose(rest&~down[i],prefix|(rest&down[i]))
        yield from choose(rest&~up[i],prefix)
    def convert(k):
        return sum(1<<bits(u) for i,u in enumerate(X) if k>>i&1)
    return tuple(convert(k) for k in choose((1<<len(X))-1,0))
covers=list(map(mask,layers))
def verify(B):
    u=(B&-B).bit_length()-1
    reached=1<<u
    frontier=[u]
    while frontier:
        u=frontier.pop()
        for s in single:
            v=u^s
            t=1<<v
            if B&t and not reached&t:
                reached|=t
                frontier.append(v)
    return reached==B
checks=0
for s,t in combinations(range(h+1),2):
    if sum(len(layers[k]) for k in range(s,t+1))<threshold: continue
    mid=sum(covers[s+1:t])
    is_s=all_ideals(s)
    is_t=all_ideals(t)
    for a,b in product(is_s,is_t):
        a=covers[s]^a
        if a and b and (B:=a|b|mid).bit_count()>=threshold:
            assert verify(B),(h,s,t,a,b,hex(B))
            checks+=1
assert max(map(len,layers))<threshold
print(f"{h=} {threshold=} {checks=}")
