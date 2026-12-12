"""Check complete non-overlapping prefix coverage and all integer totals."""
from pathlib import Path
from collections import defaultdict
src=Path(__file__).with_name("r0_shards.tsv")
rows=defaultdict(list)
for line in src.read_text().splitlines():
 if line.startswith("#"):continue
 a,b,mode,l,u,n,p,q,s,k=map(int,line.split())
 assert (a,b) in [(1,14),(2,11)] and mode in (0,1)
 assert 0<=l<u<=(3610 if mode else 361)
 exp=sum(19**4 if not mode or i//361 or i%19 else (10*19**3)
         for i in range(l,u)
         if not(mode and i//361==0 and i%19>9))
 assert n==exp and n>=p>=q>=s>=k==0
 rows[a,b,mode].append((l,u,n,p,q,s,k))
assert len(rows)==4
total=0
for keys,ls in sorted(rows.items()):
 ls.sort()
 assert ls[0][0]==0 and ls[-1][1]==(3610 if keys[2] else 361)
 assert all(x[1]==y[0] for x,y in zip(ls,ls[1:]))
 tally=[sum(row[j] for row in ls) for j in range(2,7)]
 print(keys,*tally)
 total+=tally[0]
assert total==988093822
print("All 988,093,822 normalized forms covered.")
