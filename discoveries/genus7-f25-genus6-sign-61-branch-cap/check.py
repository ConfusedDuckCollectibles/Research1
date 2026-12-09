import re,sys
from pathlib import Path
z=int(sys.argv[1]);places=(61-z)//2
assert z in (5,7)
orbits=Path(sys.argv[2]).read_bytes().splitlines()
assert len(orbits)==len(set(orbits))
for l in orbits:
    p=l.partition(b';')[0].split()
    assert int(p[0])==61 and int(p[3])==z
for path,cap in zip(sys.argv[3:],[190,150] if z==7 else [170,125]):
    a={}
    for l in open(path):
        m=re.fullmatch(r"candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)",l.strip())
        assert m,l
        i,r,b,k,s=map(int,m.groups())
        assert i not in a and 0<r<=cap and b==places and 0<=k<=b and s==0,l
        a[i]=b
    assert sorted(a)==list(range(len(orbits)))
    print('ray cap',cap,'orbits',len(orbits),'total-place choices',sum(a.values()),'surviving lifts',0)
