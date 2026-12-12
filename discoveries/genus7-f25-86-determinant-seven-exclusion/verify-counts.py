from collections import Counter
from pathlib import Path
import re
orientation=[]
for file in ('forward','reverse'):
    txt=Path(file).read_text().splitlines()
    assert txt[-1]=='classes without norm3, complement short, excluded pair, surface pair, no pair, remaining classes 16 26973 13790 2610 0 1160'
    census=Counter(); byclass=Counter()
    for line in txt[:-1]:
        l=line.split()
        assert l[0]=='surface'
        i,d,a,b,x,y=map(int,l[1:7])
        assert a*b-(x*x+x*y+5*y*y)==d
        if d==6: assert (a,b)==(5,5) and (x,y) in ((1,-2),(-1,2))
        if d==7:
            assert ((a,b)==(4,3) and (x,y) in [(0,1),(-1,1),(0,-1),(1,-1)]) or (
                     (a,b)==(6,5) and (x,y) in [(1,2),(-1,-2),(-3,2),(3,-2)])
        assert a%2 or b%2 or x%2 or y%2
        census[d]+=1; byclass[i,d]+=1
    assert census=={6:1382,7:1177,8:51},census
    orientation.append(byclass)
assert orientation[0]==orientation[1]
n=Counter()
for t in range(4):
    result=Path(f'run{t}.log').read_text()
    assert re.findall(r'directional checks (\d+)',result)==['1225']*4
    records=re.findall(r'tested (\d+) target85 (\d+) target86 (\d+) target87 (\d+) multi-singular or fiber (\d+) residual (\d+) rank4 (\d+)',result)
    assert len(records)==4
    for rec in records:
        tested,k85,k86,k87,no,rem,nd=map(int,rec)
        assert tested==2848300 and nd==175 and no+rem==k85+k86+k87
        for k,v in zip(('tested','85','86','87','excluded','residual'),(tested,k85,k86,k87,no,rem)):
            n[k]+=v
    for line in result.splitlines():
        if not line.startswith('hit '): continue
        _,typ,i,j,points,kind,*_ = line.split()
        assert typ==str(t) and points=='87' and kind in ('degenerate','split')
        n[kind]+=1
    if t<2: assert all(int(rec[-2])==0 for rec in records)
assert n['residual']==450==n['split']+n['degenerate']
assert n['split']==434 and n['degenerate']==16,n
print('marked: 26973 short, 13790 low-det, 1382 det-six, 1177 det-seven, 51 det-eight')
print('det-seven incidence and tangent counts:',dict(n))
