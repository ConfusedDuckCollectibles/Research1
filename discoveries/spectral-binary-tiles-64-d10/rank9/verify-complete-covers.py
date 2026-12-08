from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from subprocess import run,PIPE
from hashlib import sha256
import json, re
from collections import Counter
from sys import argv
ROOT=Path('census-67')
ROWS=json.load(open('rank9-classes-all.json'))
def Bfrom(K):
 p={}
 for x in K:
  while x:
   j=x.bit_length()-1
   if j not in p:p[j]=x;break
   x^=p[j]
 p=dict(sorted(p.items(),reverse=True))
 rem=[i for i in range(15) if i not in p]
 def q(x):
  for i,v in p.items():
   if x>>i&1:x^=v
  return sum(((x>>i)&1)<<j for j,i in enumerate(rem))
 return [0]+[q(1<<i) for i in range(15)]
def Walsh(s,n=512):
    a=[int(i in s) for i in range(n)]
    h=1
    while h<n:
        for t in range(0,n,h*2):
            for i in range(t,t+h):x,y=a[i],a[i+h];a[i],a[i+h]=x+y,x-y
        h*=2
    return sum(1<<i for i,x in enumerate(a) if not x)
def check(k):
    B=Bfrom(ROWS[k]['K'])
    f=ROOT/f'{k}-replay.masks';g=ROOT/f'{k}-replay.log'
    with f.open('w') as F,g.open('w') as G:
        a=run(['./covers9-replay','150000000',*map(str,B)],stdout=F,stderr=G)
    out=g.read_text().strip()
    if a.returncode!=0 or 'exhaustive 1' not in out:
        raise RuntimeError(f'incomplete replay for {k}: {out}')
    R={int(x,16) for x in f.read_text().splitlines()}
    init={Walsh(set(map(int,x.split()))) for x in (ROOT/f'cover9-{k}.txt').read_text().splitlines()}
    assert len(R)==len(init) and R==init
    print(k,'VERIFIED',out,sha256(f.read_bytes()).hexdigest(),flush=True)
with ThreadPoolExecutor(max_workers=6) as P:
 for _ in P.map(check,[i for i,r in enumerate(ROWS) if any(k.endswith(':0') for k in r['counts'])]):pass
