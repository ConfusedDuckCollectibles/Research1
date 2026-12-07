from itertools import product
from collections import Counter
from sympy import Poly,gcd
from sympy.abc import x
p=101
count=Counter(y*y%p for y in range(p))
ff=[(u**3+8*u)%p for u in range(p)]
assert 1+sum(count[f] for f in ff)==122
short=[]
for a,b in product(range(p),repeat=2):
    if (4*a**3+27*b*b)%p and 1+sum(count[(u**3+a*u+b)%p] for u in range(p))==122:
        short.append((a,b))
assert set(short)=={(8*pow(u,4,p)%p,0) for u in range(1,p)}
f=Poly(x**3+8*x,x,modulus=p)
maximum=0
for a,b in product(range(1,p),range(1,p)):
    gg=[ff[(a*u+b)%p] for u in range(p)]
    n=sum(count[h]*count[k] for h,k in zip(ff,gg))+count[pow(a,3,p)]
    if n<maximum:continue
    g=Poly((a*x+b)**3+8*(a*x+b),x,modulus=p)
    if gcd(f,g).degree():continue
    maximum=n
assert maximum<178
print("E20 reduced Weierstrass models",len(short),"max fiber count",maximum)
