import numpy as np
from hashlib import sha256
from collections import Counter
from itertools import product
q=19
chis=np.array([0]+[1 if pow(x,9,q)==1 else -1 for x in range(1,q)])
base=np.array(list(product(range(q),repeat=4)),dtype=np.int16)
for tr_model,a,b in [(6,1,9),(6,2,5),(8,0,8),(8,1,17)]:
 pts=np.array([(x,y) for x,y in product(range(q),repeat=2) if (y*y-x**3-a*x-b)%q==0],dtype=np.int16)
 x,y=pts.T
 mat1=np.stack([x**0,x,y,x*x%q])
 B=(base@mat1)%q
 ct=Counter()
 for lead in (1,2):
  counts=2+len(x)+chis[(B+lead*x*y)%q].sum(axis=1)-1
  for v in counts:ct[int(v)]+=1
  for mid in range(q):
   counts=1+int(chis[lead])+len(x)+chis[(B+(mid*x*y+lead*x**3)%q)%q].sum(axis=1)
   for i,n in zip(*[np.nonzero(counts>=49)[0],counts[counts>=49]]):ct[int(n)]+=1
 print(tr_model,a,b,{i:ct[i] for i in range(49,57) if ct[i]})
