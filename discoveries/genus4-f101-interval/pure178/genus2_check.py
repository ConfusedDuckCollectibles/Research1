from itertools import product
p=101
d=next(x for x in range(1,p) if pow(x,50,p)==100)
def add(x,y):return ((x[0]+y[0])%p,(x[1]+y[1])%p)
def mul(x,y):return ((x[0]*y[0]+d*x[1]*y[1])%p,(x[0]*y[1]+x[1]*y[0])%p)
def pol(f,x):
 a=(0,0)
 for c in f:a=add(mul(a,x),(c,0))
 return a
R=list(product(range(p),repeat=2))
sq={mul(x,x) for x in R}
def chi(x):return 0 if x==(0,0) else 1 if x in sq else -1
F=(1,0,1,1)
for s in open("genus2.out"):
 if not s.startswith("candidate"):continue
 a,b,c,t=map(int,s.split()[1:])
 ans=p*p+2+sum(chi(mul(pol(F,x),pol((1,a,b,c),x))) for x in R)
 print(a,b,c,t,ans)
