"""Mix certified alternatives on an exact, nonoverlapping partition."""
from fractions import Fraction as Q
from pathlib import Path
from screen import setup
from durable_cells import seed,check
import argparse,json
p=argparse.ArgumentParser()
p.add_argument('c');p.add_argument('cutoff',type=int)
p.add_argument('dirs',nargs='*');p.add_argument('--seed',action='append',default=[])
p.add_argument('--write',type=Path)
a=p.parse_args();c=Q(a.c);k=a.cutoff;h=setup(c,k)
arcs={}
def add(f,z):
    ints=check(z,c,k,h)
    z['source']=str(f)
    arcs.setdefault(z['lo'],[]).append(z)
for d in a.dirs:
    for f in sorted(Path(d).glob('*.json')):add(f,json.loads(f.read_text()))
for f in a.seed:
    for z in seed(f,c,h,k):add(f,z)
known={i for z in arcs.values() for t in z for i in range(t['lo'],t['hi'])}
print('Coverage of base indices',len(known),'missing',sorted(set(range(100))-known))
dp={0:(Q(0),[])}
for i in range(100):
    if i not in dp:continue
    score,arr=dp[i]
    for z in arcs.get(i,[]):
        cost=score+Q(z['C'])-Q(z['R'])
        j=z['hi']
        if j not in dp or dp[j][0]>cost:dp[j]=cost,arr+[z]
if 100 not in dp:
    print('No full nonoverlapping chain; greatest initial segment ends at',max(dp))
    raise SystemExit(2)
m,r=dp[100]
charge=sum(Q(z['C']) for z in r);reserve=sum(Q(z['R']) for z in r)
assert m==charge-reserve and sum(z['hi']-z['lo'] for z in r)==100
print('Full coverage with exact net',str(m),float(m),'charge',float(charge),'reserve',float(reserve))
if a.write and m<0:
    result=dict(c=str(c),cutoff=k,H=str(h),charge=str(charge),reserve=str(reserve),cells=r)
    a.write.write_text(json.dumps(result,indent=2))
