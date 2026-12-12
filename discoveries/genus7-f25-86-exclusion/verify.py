import re
import os
from pathlib import Path
from collections import Counter

def read(log):
    txt=Path(log).read_text()
    m=re.fullmatch(r'type (\d+) regime (\d+) seeds (\d+) (\d+) (\d+) dims((?: d\d=\d+)*) rawHits (\d+) (\d+) (\d+) fibers (\d+) (\d+) (\d+) duplicates (\d+) (\d+) (\d+) extension count tested (\d+) retained (\d+) counts((?: \d+:\d+)*)\s*',txt)
    assert m, (log,txt)
    t,mode,*seeds=map(int,m.groups()[:5])
    dims={int(k):int(n) for k,n in re.findall(r'd(\d)=(\d+)',m[6])}
    digits=list(map(int,m.groups()[6:17]))
    hs={int(k):int(n) for k,n in re.findall(r'(\d+):(\d+)',m[18])}
    assert digits[-1]==0 and sum(hs.values())==digits[-2]
    assert all(k not in range(452,457) for k in hs),hs
    assert sum(seeds)==sum(dims.values()),(seeds,dims)
    return t,mode,seeds,dims,digits,hs

for i in range(5):
    x=read(f'fwd{i}.log'); y=read(f'quick{i}.log')
    assert x==y and x[:3]==(i,3,[176400,708050 if i==0 else 749700,31850])
    assert not Path(f'fwd{i}.hits').stat().st_size
    assert not Path(f'quick{i}.hits').stat().st_size
    if os.environ.get('FULL_SCALAR')=='1':
        raw=[0,0,0];ds=Counter();seeds=[0]*3
        for j in range(3):
            t,mode,s,d,v,h=read(f'run{i}-{j}')
            assert (t,mode)==(i,j) and not Path(f'hits{i}-{j}').stat().st_size
            ds.update(d); raw=[a+b for a,b in zip(raw,v[:3])]
            seeds=[a+b for a,b in zip(seeds,s)]
        assert (seeds,ds,raw)==(x[2],x[3],x[4][:3])
    print(i,'seeds',x[2],'kernels',x[3],'raw hits',x[4][:3],'extension tested',x[4][-2],'survivors',x[4][-1])
