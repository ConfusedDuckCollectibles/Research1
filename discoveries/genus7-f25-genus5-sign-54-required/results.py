"""Check that all tested covers/branches are accounted for and excluded."""
import sys
from collections import Counter
from pathlib import Path
from math import comb
minimum=int(sys.argv[1])
assert minimum in (57,60)
def rows(f):
    return [tuple(map(int,l.split())) for l in Path(f).read_text().splitlines()]
sc={}
for i in range(2):
    for row in rows(f"covers{i}.out"):
        j,a,b,s,n1,n2,z1=row
        assert i==j and minimum<=n1<=69
        assert (j,a,b) not in sc
        sc[j,a,b]=(s,n1,n2,z1)
vis={}
for row in rows("higher.out"):
    j,a,b,s,n1,n2,n3,z1,z2,z3,targets=row
    assert sc[j,a,b]==(s,n1,n2,z1) and (j,a,b) not in vis
    assert targets>0
    vis[j,a,b]=(n1,z1)
out=set()
candidates=Counter()
for name in sys.argv[2:]:
    for j,a,b,n1,rows_used,pairs,unclassified,hits in rows(name):
        assert (j,a,b) not in out
        out.add((j,a,b))
        want,z1=vis[j,a,b]
        assert n1==want and (n1-z1)%2==0 and pairs==comb((n1-z1)//2,2)
        assert rows_used>0 and unclassified==hits==0
        candidates[n1]+=2*pairs
assert out==set(vis)
print("N1(D),passed_N2_before_smooth,passed_smooth_and_N3,rational_pair_orientations,survivors")
for n in range(minimum,70,3):
    print(n,sum(f[1]==n for f in sc.values()),sum(f[0]==n for f in vis.values()),candidates[n],0,sep=",")
