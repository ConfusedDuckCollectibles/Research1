from base50 import *
import sympy as sp
X=sp.symbols('x')
h=[1,0,1,3,0,1]
def ev(f,x):
 r=0
 for c in f[::-1]:r=(r*x+c)%p
 return r
def divroot(f,x):
 f=list(f)
 while len(f)>1 and not f[-1]:f.pop()
 m=0
 while ev(f,x)==0:
  assert len(f)>1
  g=[f[-1]]
  for c in f[-2:0:-1]:g.append((c+x*g[-1])%p)
  f=g[::-1]
  m+=1
 return m,ev(f,x)
def norm(f,b):
 g=[0]*7
 for i,a in enumerate(f):
  for j,c in enumerate(f):g[i+j]+=a*c
 for i,v in enumerate(h):g[i]-=b*b*v
 return [a%p for a in g]
def odddegree(f):
 a=sp.Poly.from_list(list(f)[::-1],X,modulus=p)
 return sum(z.degree() for z,j in a.sqf_list()[1] if j%2)
ys=[[y for y in range(p) if y*y%p==ev(h,x)] for x in range(p)]
hp=[(i*h[i])%p for i in range(1,len(h))]
def count(A,b):
 if A[3]: n=1+chi1[A[3]]
 elif b: n=1
 elif A[2]:n=1+chi1[A[2]]
 elif A[1]:n=1+chi1[A[1]]
 else:n=1+chi1[A[0]]
 N=None
 for x,Y in enumerate(ys):
  if not Y:continue
  a=ev(A,x)
  for y in Y:
   v=(a+b*y)%p
   if v:n+=1+chi1[v]
   elif b and not y:n+=1
   elif b:
    if N is None:N=norm(A,b)
    m,z=divroot(N,x)
    n+=1 if m%2 else 1+chi1[z*(a-b*y)%p]
   else:
    m,z=divroot(A,x)
    if y:n+=1 if m%2 else 1+chi1[z]
    else:n+=1+chi1[z*pow(ev(hp,x),-m,p)%p]
 return n
def branch(A,b):
 if b:return odddegree(norm(A,b))+(1 if not A[3] else 0)
 a=sp.Poly.from_list(list(A)[::-1],X,modulus=p)
 H=sp.Poly.from_list(h[::-1],X,modulus=p)
 return 2*sum(z.degree()-sp.gcd(H,z).degree() for z,j in a.sqf_list()[1] if j%2)
def reps():
 for i in range(5):
  for l in (1,2):
   for tail in itertools.product(range(p),repeat=4-i):
    f=(0,)*i+(l,)+tail
    yield f[:4],f[4]
if __name__=='__main__':
 H=sp.Poly.from_list(h[::-1],X,modulus=p)
 print('gcd:',sp.gcd(H,H.diff()),'counts:',1+sum(map(len,ys)),n2(h))
 hs={}; checked=0
 for A,b in reps():
  n=count(A,b);checked+=1
  if n>=49:
   r=branch(A,b)
   hs[n,r]=hs.get((n,r),0)+1
   if r==2:print('GENUS4 HIGH',A,b,n,flush=True)
 print(checked,sorted(hs.items()))
