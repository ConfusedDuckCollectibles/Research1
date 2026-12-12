from pathlib import Path
from collections import Counter

def conjugate(c):
    return (c[0]+c[1],-c[1])

def equivalents(a,b):
    return {(x*s,y*s) for x,y in [(a,b),conjugate((a,b))] for s in [-1,1]}

for path in ['forward','reverse']:
    rows=Path(path).read_text().splitlines()
    counts=Counter()
    for row in rows[:-1]:
        tag,i,d,a,b,x,y,*rest=row.split()
        assert tag=='surface'
        i,d,a,b,x,y=map(int,(i,d,a,b,x,y))
        degrees=tuple(sorted([a,b]))
        c=x,y
        assert d==a*b-x*x-x*y-5*y*y
        if d==6: assert degrees==(5,5) and c in equivalents(-1,2)
        if d==7 and degrees==(3,4): assert c in equivalents(0,1)
        elif d==7: assert degrees==(5,6) and c in equivalents(1,2)
        if d==8: assert degrees==(4,7) and c in equivalents(0,2)
        if d==11: assert i==4 and degrees==(4,4) and c in equivalents(0,1)
        counts[d,degrees]+=1
    assert counts=={(6,(5,5)):24,(7,(3,4)):124,(7,(5,6)):76,(8,(4,7)):20,(11,(4,4)):1},counts
    assert rows[-1].split()[-6:]==['0','1776','697','245','0','13']
    print(path,dict(sorted(counts.items())))
