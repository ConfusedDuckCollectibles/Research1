from sympy import Matrix,Rational, eye
# quaternion a+b*w+(c+d*w)*j, w^2=-1-w, j^2=-5, j*w=bar(w)*j
def mulc(x,y):
 a,b=x;c,d=y
 return (a*c-b*d,a*d+b*c-b*d)
def bar(x): return (x[0]-x[1],-x[1])
def m(x,y):
 a,b=tuple(x[:2]),tuple(x[2:]);c,d=tuple(y[:2]),tuple(y[2:])
 s,t=mulc(a,c),mulc(b,bar(d));u,v=mulc(a,d),mulc(b,bar(c))
 return Matrix([s[i]-5*t[i] for i in range(2)]+[u[i]+v[i] for i in range(2)])
def cb(x):
 return Matrix([x[0]-x[1],-x[1],-x[2],-x[3]])
E=eye(4)
O=Matrix.hstack(E[:,0],E[:,1],E[:,3],Matrix([1,2,1,2])/3)
o=[O[:,i] for i in range(4)]; oi=O.inv()
assert all(all(n.q==1 for n in oi*m(x,y)) for x in o for y in o)
R=[Matrix.hstack(*[oi*m(x,y) for x in o]) for y in o]
def bt(x,y):
 u=m(cb(x),y)
 return 2*u[0]-u[1]
G=Matrix(4,4,lambda i,j:bt(o[i],o[j]))
assert G.det()==25
# choose Morita idempotent e and r in eO(1-e) robustly at each split prime
from itertools import product
def mod(x,p):return x.applyfunc(lambda a:int(a)%p)
for p in [2,3]:
 from functools import lru_cache
 l=[Matrix(v) for v in product(range(p),repeat=4)]
 def mul(x,y):return mod(oi*m(O*x,O*y),p)
 one=E[:,0];zero=E[:,0]*0
 e=next(v for v in l if v!=one and v!=zero and mul(v,v)==v)
 r=next(mul(mul(e,v),one-e) for v in l if mul(mul(e,v),one-e)!=zero)
 with open(f'morita{p}.txt','w') as file:
  print(*list(e),*list(r),file=file)
with open('init.txt','w') as file:
 for g in [G,*R[1:]]:
  for i in range(16):
   print(*[int(g[i%4,j%4]) if i//4==j//4 else 0 for j in range(16)],file=file)
print('G',G,'det=',G.det(),'O',O)
