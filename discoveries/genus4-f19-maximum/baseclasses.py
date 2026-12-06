from base50 import *
from cover50 import h
z=set()
for L in (1,2):
 for a,b,c,d in itertools.product(range(p),repeat=4):
  coeff=(a,b,c,d,0,L)
  if sum(chi1[(a+b*x+c*x2+d*x3+L*x5)%p] for x,x2,x3,x5 in xs)==15 and n2(coeff)==323:z.add(coeff)
orbit={tuple(c*pow(d,i,p)*h[i]%p for i in range(6)) for d in range(1,p) for c in sq1 if c*pow(d,5,p)%p in (1,2)}
assert z==orbit and len(z)==18
print(len(z))
lower=sum((1+chi1[(x**3+8)%p])*(1+chi1[(x**3-9*x*x-5)%p]) for x in range(p))
assert lower==46
print('Howe curve:',lower+2)
