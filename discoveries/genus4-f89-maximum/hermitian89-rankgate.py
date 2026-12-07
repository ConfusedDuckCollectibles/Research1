"""Necessary mod-two gate on the saturated O-Hermitian matrix."""
import json,sys
from pathlib import Path
from collections import Counter
from itertools import product
def xor(xs):
 o=0
 for x in xs:o^=x
 return o
def length(v):
 r={0}
 for x in v:r|={x^y for y in r}
 return len(r)
def act(H):return [sum((H[i][j][0]%2)<<i for i in range(4)) for j in range(4)]
def graphs(H,r):
 L=act(H)
 Z=sorted({xor(L[j] for j in range(4) if i>>j&1) for i in range(16)})
 if len(Z)!=1<<r:return
 for C in product(Z,repeat=4):
  if all((C[i]>>j^C[j]>>i^H[i][j][1])&1==0 for i in range(4) for j in range(i)):
   yield C
if __name__=='__main__':
 for r in map(int,sys.argv[1:]):
  d=1<<(4-r)
  F=Path(f'hermitian-89-d{d}.json')
  if not F.exists():continue
  D=json.loads(F.read_text())
  hist=Counter();keep=[]
  for H in D:
   L=act(H)
   if length(L)!=1<<r:hist['wrong real rank']+=1;continue
   G=list(graphs(H,r))
   hist[len(G)]+=1
   if G:keep.append(H)
  print(r,'matrix overcount',len(D),dict(hist),flush=True)
  Path(f'hermitian89-r{r}-rankgate.json').write_text(json.dumps(keep)+'\n')
