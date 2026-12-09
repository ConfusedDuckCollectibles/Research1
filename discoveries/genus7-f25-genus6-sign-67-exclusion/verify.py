"""Compare the complete raw normalized census and both reciprocal tests."""
import re
import sys
from orbit import mul, norms

def load(path,alternate=False):
    lines=open(path,encoding='utf-8').read().splitlines()
    data=set()
    for l in lines[:-1]:
        m=re.fullmatch(r"candidate N 67 A((?: \d+){6}) B((?: \d+){4})",l)
        assert m,l
        a=list(map(int,''.join(m.groups()).split()))
        if alternate:a=[x%5+5*(2*(x//5)%5) for x in a]
        last=next((x for x in reversed(a[6:]) if x),0)
        if last:a=[mul(x,norms[last]) for x in a]
        data.add(tuple(a))
    assert len(data)==len(lines)-1
    s=re.fullmatch(r"tasks 32553 frames (\d+) raw (\d+) smooth (\d+)",lines[-1])
    assert s and int(s[3])==len(data)
    return data,int(s[2])

a,n=load(sys.argv[1]);b,m=load(sys.argv[2],True)
assert a==b and n==m
print('rational loss five, before smoothness',n)
print('reduced sections across both searches',len(a))

if len(sys.argv)>3:
    lifts=[]
    with open(sys.argv[3]) as source:
        for line in source:
            profile=[int(t) for t in line.partition(';')[0].split()]
            assert len(profile)==6
            z=profile[3]
            assert z in (1,3,5)
            lifts.append((67-z)//2)
    for path,cap in zip(sys.argv[4:],[420,520]):
        rows={}
        for l in open(path):
            p=re.fullmatch(r"candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)",l.strip())
            assert p,l
            i,r,b,k,s=map(int,p.groups())
            assert i not in rows and b==lifts[i] and 0<r<=cap and 0<=k<=b and s==0
            rows[i]=b
        assert set(rows)==set(range(len(lifts)))
        print('relation cap',cap,'sections',len(rows),'total-place choices',sum(rows.values()),'surviving lifts',0)
