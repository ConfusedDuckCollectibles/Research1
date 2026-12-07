from pathlib import Path
from itertools import product
from collections import Counter
import sys
d=Path(sys.argv[1] if len(sys.argv)>1 else 'covers89-shards')
rows=Counter()
targets=[]
for twist,z in product((0,1),(1,3)):
 for top in (4,5):
  for c3,c4 in product(range(89),(z,) if top==4 else range(89)):
   key=(twist,top,z,c3,c4)
   F=d/('-'.join(map(str,key)))
   if not F.exists():continue
   *hits,row=F.read_text().splitlines()
   s,t,p,a,b,c,_,N,_,h=row.split()
   assert s=='shard' and tuple(map(int,(t,p,a,b,c)))==key
   assert int(N)==89**3-(89**2 if twist and not c3 else 0)
   assert int(h)==len(hits)
   rows[twist,'shards']+=1; rows[twist,'count']+=int(N)
   targets.extend((key,v) for v in hits)
print(dict(rows),'targets',len(targets),targets[:10],flush=True)

if '--complete' in sys.argv:
 assert not targets
 assert [rows[i,'shards'] for i in range(2)]==[16020,16020]
 assert [rows[i,'count'] for i in range(2)]==[11293603380,11292177600]
