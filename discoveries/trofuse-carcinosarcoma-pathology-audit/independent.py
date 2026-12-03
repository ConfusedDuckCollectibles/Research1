from math import comb
from fractions import Fraction as F
from itertools import product
# Independent check using reconstructed status lists instead of arm difference formulas.
P=[[1]*23+[0]*2+[-1]*2,[1]*11+[0]*8+[-1]*2]
r=[]
for a0,a1 in product(product([0,1],repeat=2),repeat=2):
 a,b=(list(filter(lambda x:x>=0,p))+list(q) for p,q in zip(P,[a0,a1]))
 r.append(sum(a)*F(1,len(a))-sum(b)*F(1,len(b)))
assert min(r)==F(44,189) and max(r)==F(76,189)
out=[]
for x,y in [(9,10),(12,7)]:
 count=comb(23,x)*comb(4,13-x)*comb(11,y)*comb(10,10-y)
 assert count>0
 deaths=x+y+2
 assert deaths==21
 out.append(F(x-y-2,14))
print(min(r),max(r),[str(x) for x in out])
assert out==[F(-3,14),F(3,14)]
