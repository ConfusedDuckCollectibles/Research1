"""Verify coverage, survivor count and case tally for the sign-cover exclusion."""
from collections import Counter
from math import comb
from pathlib import Path
import sys

tag=sys.argv[1] if len(sys.argv)>1 else "main"
assert tag in ("main","alt")
def rows(name):
    with Path(name).open() as f:
        for l in f:
            yield tuple(map(int,l.split()))

print("class,normalized_sections_after_N2,orbit_representatives,after_N3_and_smoothness,oriented_pairs,lifts")
for j in (0,1):
    raw=sum(1 for _ in rows(f"cover{j}.out"))
    canon={}
    for row in rows(f"{tag}-canon{j}.out"):
        h,a,b,s,u,v,z=row
        assert j==h and u==54 and (a,b) not in canon
        canon[a,b]=(s,u,v,z)
    ext={}
    for h,a,b,s,u,v,w,z,z2,z3,n in rows(f"{tag}-extended.out"):
        if h!=j:
            continue
        assert canon[a,b]==(s,u,v,z) and (a,b) not in ext and n>0
        ext[a,b]=z
    checked=set()
    pair_count=0
    for h,a,b,n1,R,pairs,unknown,lifts in rows(f"{tag}-ray.out"):
        if h!=j:
            continue
        assert n1==54 and lifts==unknown==0 and R>0 and (a,b) not in checked
        assert (54-ext[a,b])%2==0 and pairs==comb((54-ext[a,b])//2,2)
        checked.add((a,b))
        pair_count+=pairs*2
    assert checked==set(ext)
    print(j,raw,len(canon),len(ext),pair_count,0,sep=",")
