from collections import Counter
from itertools import product
p=101
sq={x*x%p for x in range(1,p)}
chi=[0]+[1 if x in sq else -1 for x in range(1,p)]
f=[chi[(x*x*x+x+35)%p] for x in range(p)]
assert sum(f)==19 and f.count(0)==0
cnt=Counter()
for a,b in product(range(1,p),range(p)):
 if (a,b)==(1,0):continue
 g=[f[(a*x+b)%p] for x in range(p)]
 n=p+1+sum(f)+sum(g)+chi[a]+sum(u*v for u,v in zip(f,g))
 cnt[n]+=1
assert max(cnt)==174 and sum(cnt.values())==10099
print('fiber products',sum(cnt.values()),'max',max(cnt))
