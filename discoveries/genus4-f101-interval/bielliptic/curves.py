from itertools import product
from collections import defaultdict
p=101
sq={x*x%p for x in range(1,p)}
T=[0]+[1 if x in sq else -1 for x in range(1,p)]
scales={(u**4%p,u**6%p) for u in range(1,p)}
data=defaultdict(list)
for a,b in product(range(p),repeat=2):
 if (4*a**3+27*b*b)%p==0:continue
 if (a,b)!=min((a*u%p,b*v%p) for u,v in scales):continue
 sc=sum(T[(x**3+a*x+b)%p] for x in range(p))
 if sc>=15:
  data[sc].append((a,b))
for k in sorted(data):
 for a,b in data[k]:print(k,a,b,102+k,sum((x**3+a*x+b)%p==0 for x in range(p)))
