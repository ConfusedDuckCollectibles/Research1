"""Independent arithmetic screen (does not replace the full replay)."""
import argparse
import json
from hashlib import sha256
from collections import Counter
from math import gcd, lcm
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument('path',type=Path)
a=p.parse_args()
seen=set()
total=0
for f in sorted(a.path.glob('root-*.jsonl')):
    ix=int(f.stem.split('-')[-1])
    seen.add(ix)
    checks=0
    events=0
    count=Counter()
    hash_=sha256()
    with f.open('rb') as h:
        for line in h:
            hash_.update(line)
            item=json.loads(line)
            events+=1
            if item[0] in ("dual","keep"):
                count[(item[0],item[1])]+=1
            else:
                count[(item[0],None)]+=1
            if item[0] != 'dual':
                continue
            _,kind,target,terms=item
            assert terms and target in ([0]*9,[0]*8+[1])
            nums=[]
            dens=[]
            for row,right,fraction in terms:
                u,_,v=fraction.partition('/')
                n,d=int(u),int(v or '1')
                assert n>=0 and d>0 and gcd(n,d)==1
                nums.append(n)
                dens.append(d)
            D=lcm(*dens)
            weights=[n*(D//d) for n,d in zip(nums,dens)]
            for j,t in enumerate(target):
                assert sum(v*row[j] for v,(row,_,_) in zip(weights,terms))==t*D
            rhs=sum(v*b for v,(_,b,_) in zip(weights,terms))
            assert rhs>=153*D if target[-1] else rhs>0
            checks+=1
    assert item[0]=='complete'
    stats=item[2]
    splits=count['split',None]
    survivors=stats.get('survived',0)
    assert stats.get('sign nodes',0)==2*splits+survivors
    assert count['dual','signed']==splits+survivors
    assert count['keep','signed']==splits-survivors
    assert count['dual','profile']==stats.get('global LP',0)
    assert count['shard',None]==count['root_begin',None]==count['root_end',None]==count['complete',None]==1
    total+=checks
    print(ix,events,checks,hash_.hexdigest(),flush=True)
print(f'{len(seen)}/45 complete roots; arithmetic screen: {total} duals')
