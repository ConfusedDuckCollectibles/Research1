#!/usr/bin/env python3
from pathlib import Path
import re
from collections import Counter

B = list(map(int, re.search(r"\bB=\{([^}]+)\}", Path("data.hpp").read_text())[1].split(",")))
ALL = (1<<256)-1
tiles = [sum(1<<(y^b) for b in B) for y in range(256)]
contain = [sum(1<<i for i,t in enumerate(tiles) if t>>x&1) for x in range(256)]
overlap = [sum(1<<i for i,t in enumerate(tiles) if t&u) for u in tiles]
reps = {}
nsol = nodes = 0
def walsh_zeroes(a):
    w = [0]*256
    for i in a:w[i]=1
    for h in (1,2,4,8,16,32,64,128):
        for i in range(0,256,2*h):
            for j in range(i,i+h):
                x,y=w[j],w[j+h]
                w[j],w[j+h]=x+y,x-y
    return sum(1<<i for i,x in enumerate(w) if x==0)
def visit(uncovered, possible, seq):
    global nsol,nodes
    nodes+=1
    if not uncovered:
        assert len(seq)==16
        nsol+=1
        reps.setdefault(walsh_zeroes(seq), tuple(sorted(seq)))
        return
    # Use largest coordinate in a tie, and highest shift first.
    remain=uncovered
    best=(1<<257)-1
    nbest=257
    while remain:
        d=remain.bit_length()-1
        remain ^= 1<<d
        b=possible&contain[d]
        n=b.bit_count()
        if n<nbest: best,nbest=b,n
        if nbest==0:return
        if nbest==1:break
    while best:
        d=best.bit_length()-1
        best ^= 1<<d
        visit(uncovered ^ tiles[d], possible & ~overlap[d], seq+[d])
visit(ALL^tiles[0],ALL&~overlap[0],[0])
assert nsol==12096 and len(reps)==1788
print("Independent exact cover nodes", nodes, "solutions",nsol,"distinct zero masks",len(reps))
def minimize(mask_to_rep):
    out={}
    for m in sorted(mask_to_rep,key=int.bit_count):
        if not any(m&n==n for n in out): out[m]=mask_to_rep[m]
    return out
minimal=minimize(reps)
print("Minimal masks:",len(minimal), sorted(Counter(m.bit_count() for m in minimal).items()))
other={}
for line in Path("minimal-reps.txt").read_text().splitlines():
    v=list(map(int,line.split()));assert len(v)==16
    cell=[b^x for b in B for x in v]; assert len(set(cell))==256
    other[walsh_zeroes(v)]=v
assert other.keys()==minimal.keys()
print("The two complete minimal-mask catalogues agree.")
