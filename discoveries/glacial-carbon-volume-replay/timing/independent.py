"""Independent check via a regular 0.005 ka grid, without transition detection."""
from pathlib import Path
from sys import argv
from replay import get, SITES, STAGES
sites=[[ (int(a*200),int(v*10)) for a,v in get(s,Path(argv[1]),False)] for s in SITES]
expect={"5e to 5d-b":(0.629,11.223),"5a to 4":(5.633,32.331),"3 to 2":(-8.7525,2.328)}
for name,w in STAGES.items():
    a,b,c=(k*200 for k in w)
    low=[float("inf")]*4
    high=[-float("inf")]*4
    for shift in range(-1000,1001):
        for i,series in enumerate(sites):
            new=[];old=[]
            for t,v in series:
                if a<=t+shift<b:new.append(v)
                if b<=t+shift<c:old.append(v)
            if not (new and old):continue
            D=(sum(new)/len(new)-sum(old)/len(old))/10
            low[i]=min(low[i],D);high[i]=max(high[i],D)
    ans=(sum(low[2:])-sum(high[:2]))/2,(sum(high[2:])-sum(low[:2]))/2
    assert max(abs(x-y) for x,y in zip(ans,expect[name])) < .00051,(name,ans)
    print(name,*(f"{x:.5f}" for x in ans))
