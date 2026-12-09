"""Require complete agreement across field presentations and both ray tests."""
import re
import sys

def mul(x,y):
    a,b=x%5,x//5
    c,d=y%5,y//5
    return (a*c+2*b*d)%5+5*((a*d+b*c)%5)

sq={mul(a,a) for a in range(1,25)}
ns=next(a for a in range(1,25) if a not in sq)

def normalize(a):
    last=next((x for x in reversed(a[6:]) if x),0)
    if not last:return tuple(a)
    goal=1 if last in sq else ns
    d=next(x for x in sq if mul(x,last)==goal)
    return tuple(mul(x,d) for x in a)

def load(path,alternate=False):
    lines=open(path,encoding='utf-8').read().splitlines()
    data=set()
    for l in lines[:-1]:
        m=re.fullmatch(r"candidate N (\d+) A((?: \d+){6}) B((?: \d+){4})",l)
        assert m,l
        n,a,b=m.groups()
        p=list(map(int,(a+b).split()))
        if alternate:p=[x%5+5*(2*(x//5)%5) for x in p]
        data.add((int(n),normalize(p)))
    assert len(data)==len(lines)-1
    assert lines[-1]=='tasks 32553 frames 84 raw 94032 142978 102460 smooth 144 34 276'
    return data

a=load(sys.argv[1]);b=load(sys.argv[2],True)
assert a==b and len(a)==454
for n in (70,71,72):
    print('smooth representatives at',n,':',sum(x[0]==n for x in a))
for path,rows in zip(sys.argv[3:],[420,520]):
    lines=open(path,encoding='utf-8').read().splitlines()
    found=set()
    for l in lines:
        m=re.fullmatch(r"candidate (\d+) relations (\d+) branches 34 min-consistent-rank 31 survivors 0",l)
        assert m,l
        n,r=map(int,m.groups());assert r==rows
        found.add(n)
    assert found==set(range(6)) and len(lines)==6
    print('relation cap',rows,': 6 sections, 204 possible branch positions, 0 lifts')
