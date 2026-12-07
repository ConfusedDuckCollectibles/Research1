from pathlib import Path
from collections import Counter
P=61
expect={(t,s):(P**max(0,t-2)*(P if t else 1)) for t in range(6) for s in range(P if t>=2 else 1)}
for stem in ['2-0','3-24','6-8']:
 D=Path('triple-stable-bitshards-'+stem)
 c=Counter()
 for key,k in sorted(expect.items()):
  f=D/('-'.join(map(str,key)))
  if not f.exists():continue
  *hits,l=f.read_text().splitlines()
  s,t,j,_,n,_,h=l.split()
  assert s=='shard' and (int(t),int(j))==key and int(n)==k and int(h)==len(hits)
  for row in hits:
   _,*X=row.split();X=list(map(int,X))
   assert X[int(t)]==1 and not any(X[int(t)+1:])
   print(stem,row)
  c.update(shards=1,settings=k,hits=len(hits))
 print(stem,dict(c),'target',len(expect),sum(expect.values()),flush=True)
