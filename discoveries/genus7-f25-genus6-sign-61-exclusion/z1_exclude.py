"""Run restartable reciprocal relation checks for the one-rational-branch case."""
from hashlib import sha256
from pathlib import Path
import json
import fcntl
import os
import re
import subprocess
import sys
import time

root=Path(__file__).resolve().parent
profiles=root/'z1-profile-shards'
interpolated=os.environ.get('RAY_IMPL','interpolate')=='interpolate'
out=root/('z1-ray-interpolated' if interpolated else 'z1-ray-shards')
out.mkdir(exist_ok=True)
env={**os.environ,'OMP_NUM_THREADS':os.environ.get('RAY_THREADS','1')}

def parse(path, rows, maxrank):
    seen=set(); live=[]; branches=0
    for line in path.read_text().splitlines():
        r=re.fullmatch(r'candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)',line)
        assert r,line
        j,n,b,k,v=map(int,r.groups())
        assert 0<=j<rows and j not in seen and 0<n<=maxrank and b==30 and 0<=k<=30 and 0<=v<=30
        seen.add(j);branches+=b
        if v:live.append(j)
    assert len(seen)==rows
    return branches,sorted(live)

def work(f):
    path=out/(f.stem+'.lock')
    with path.open('a') as lock:
        try:fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return
        work_unlocked(f)

def work_unlocked(f):
    stem=f.stem
    mark=out/(stem+'.json')
    if mark.exists(): return
    input_=profiles/(stem+'.orbits')
    m=json.loads(f.read_text())
    assert sha256(input_.read_bytes()).hexdigest()==m['canonical_sha256']
    result={'lo':m['lo'],'hi':m['hi'],'orbits':m['orbits_in_shard'],'input_sha256':m['canonical_sha256']}
    for tag,prog,s in [('A',root/'ray-sse',4591),('B',root/'p1/rayfast',5713)]:
        if interpolated:prog=root/'ray-interpolate'
        path=out/(stem+'-'+tag+'.log')
        if not path.exists():
            tmp=path.with_suffix('.part')
            with input_.open() as r,tmp.open('w') as w:
                subprocess.run([prog,str(s),'64'],stdin=r,stdout=w,env=env,check=True)
            parse(tmp,result['orbits'],64)
            tmp.replace(path)
        n,live=parse(path,result['orbits'],64)
        result[tag]={'choices':n,'surviving_orbits':live,'sha256':sha256(path.read_bytes()).hexdigest()}
    t=mark.with_suffix('.json.part')
    t.write_text(json.dumps(result,sort_keys=True)+'\n')
    t.replace(mark)
    print(stem,result['orbits'],'surviving orbits A/B:',len(result['A']['surviving_orbits']),len(result['B']['surviving_orbits']),flush=True)

while True:
    tasks=sorted(p for p in profiles.glob('*.json') if re.fullmatch(r'\d{4}-\d{4}\.json',p.name))
    for t in tasks: work(t)
    if '--follow' not in sys.argv or sum(int(t.stem.split('-')[1])-int(t.stem.split('-')[0]) for t in tasks)==5601:break
    time.sleep(5)
