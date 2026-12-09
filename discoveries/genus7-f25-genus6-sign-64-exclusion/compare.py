"""Compare censuses as multisets of section orbits across field presentations."""
from collections import Counter
from orbit import canonical, normalize
import sys,re
def parse(s):
    q=re.fullmatch(r"candidate N 64 A((?: \d+){6}) B((?: \d+){4})",s.strip())
    assert q,s
    a=tuple(map(int,''.join(q.groups()).split()))
    assert len(a)==10
    return a
def load(path,alt=False):
    found=Counter(); seen=set();raw=0;lines=0;summaries=0
    for line in open(path):
        if line.startswith("tasks"):
            q=re.fullmatch(r"tasks 5601 frames (\d+) raw (\d+) smooth (\d+)",line.strip())
            assert q,line
            m,n=map(int,q.groups()[1:])
            assert n==lines
            raw+=m;lines=0;summaries+=1
            continue
        x=parse(line)
        assert x not in seen
        seen.add(x);lines+=1
        if alt:x=tuple(v%5+5*(2*(v//5)%5) for v in x)
        found[canonical(x)]+=1
    assert not lines and summaries
    return found,raw
a,p=load(sys.argv[1]);b,q=load(sys.argv[2],True)
assert a==b and p==q,(len(a),len(b),p,q)
print("raw sections under one B per orbit",p)
print("smooth sections under one B per orbit",sum(a.values()),"section orbits",len(a))
