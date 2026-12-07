from collections import Counter
from itertools import product
from pathlib import Path
D=Counter()
for i,t,z in product(range(6),range(5),(1,3)):
 for c in range(89) if t==4 else ((z,) if t==3 else (0,)):
  path=Path('genus2-double89-shards',f'{i}-{t}-{z}-{c}')
  if not path.exists():continue
  *hits,row=path.read_text().splitlines()
  s,j,u,v,w,_,tested,_,g,_,b,_,m,_,h=row.split()
  assert s=='shard' and (int(j),int(u),int(v),int(w))==(i,t,z,c)
  assert int(tested)==89**min(t,3) and len(hits)==int(h)
  D[i,'shards']+=1;D[i,'tested']+=int(tested);D[i,'gate']+=int(g);D[i,'branch']+=int(b);D[i,'hits']+=int(h)
for row in range(6):
 a=[D[row,k] for k in ('shards','tested','gate','branch','hits')]
 print(row,a,flush=True)
 assert a==[186,126910442,[160484,160007,159978,160687,158986,159781][row],[2,7,0,10,0,8][row],0]
