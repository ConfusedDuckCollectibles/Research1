"""Prepare checkpointed geometric/point profiles and exact canonical ray inputs."""
from ast import literal_eval
from functools import lru_cache
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from orbit import canonical

root=Path(__file__).resolve().parent
source=root/'shards-z1-field1'
out=root/'z1-profile-shards'
out.mkdir(exist_ok=True)
env={**os.environ,'OMP_NUM_THREADS':os.environ.get('PROFILE_THREADS','1')}

@lru_cache(None)
def branch_profiles(text):
    rows=[tuple(p.count(i) for i in (1,2,3)) for p,t in literal_eval(text) if t==(1,)]
    assert rows and all(a==1 for a,b,c in rows)
    return rows

def target_keys():
    keys=set()
    for line in (root/'p3/formal-fast-1.out').open():
        a,sep,s=line.rstrip().partition(') ')
        assert sep
        h=a[1:].split(', ')
        assert len(h)==7 and h[:2]==['1','-25'] and h[-1]=='0'
        b,c=map(int,h[2:4])
        keys.update((61,201+2*b,14626+15*b+3*c,*z) for z in branch_profiles(s))
    k=sorted({(n2,z1,z2) for _,n2,_,z1,z2,_ in keys})
    assert len(keys)==4824 and len(k)==71
    assert ''.join('%d %d %d\n'%x for x in k)==(root/'z1-arithmetic/early-fast.txt').read_text()
    return keys
keys=target_keys()
keypath=root/'z1-arithmetic/early-fast.txt'

def work(p):
    stem=p.stem
    done=out/(stem+'.json')
    if done.exists():
        return False
    footer=subprocess.check_output(['tail','-1',p],text=True)
    m=re.fullmatch(r'tasks (\d+) frames (\d+) raw (\d+) smooth (\d+)\n',footer)
    assert m, p
    lo,hi=map(int,stem.split('-'));assert int(m[1])==hi-lo
    stats={'lo':lo,'hi':hi,'smooth':int(m[4]),'pass2':0,'match':0}
    matched={}
    with p.open() as f:
        proc=subprocess.Popen([root/'profile_orbit',keypath],stdin=f,stdout=subprocess.PIPE,text=True,env=env)
        for row in proc.stdout:
            a,sep,b=row.rstrip().partition('; ')
            assert sep
            profile=tuple(map(int,a.split()))
            assert len(profile)==6 and profile[0]==61 and profile[3]==1
            stats['pass2']+=1
            if profile not in keys: continue
            stats['match']+=1
            words=b.split()
            assert words[:4]==['candidate','N','61','A'] and words[10]=='B'
            raw=tuple(map(int,words[4:10]+words[11:]))
            k=canonical(raw)
            assert k==canonical(k)
            same=matched.setdefault(k,profile)
            assert same==profile
        assert proc.wait()==0
    stats['orbits_in_shard']=len(matched)
    z=out/(stem+'.orbits')
    tmp=z.with_suffix('.part')
    with tmp.open('w') as f:
        for k,a in sorted(matched.items()):
            v=' '.join(map(str,a))
            x=' '.join(map(str,k[:6]))
            y=' '.join(map(str,k[6:]))
            f.write(f'{v} ; candidate N 61 A {x} B {y}\n')
    assert len(matched)==sum(1 for _ in tmp.open())
    stats['canonical_sha256']=sha256(tmp.read_bytes()).hexdigest()
    tmp.replace(z)
    x=done.with_suffix('.json.part')
    x.write_text(json.dumps(stats,sort_keys=True)+'\n')
    x.replace(done)
    print(json.dumps(stats,sort_keys=True),flush=True)
    return True

while True:
    task=sorted(p for p in source.glob('*.out') if re.fullmatch(r'\d{4}-\d{4}\.out',p.name))
    for p in task: work(p)
    if '--follow' not in sys.argv or sum(int(p.stem.split('-')[1])-int(p.stem.split('-')[0]) for p in task)==5601:break
    time.sleep(5)
