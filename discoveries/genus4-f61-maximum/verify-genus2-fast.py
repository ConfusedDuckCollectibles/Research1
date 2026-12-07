"""Independent exact NumPy/ZZ-polynomial audit of four cover overcounts."""
import sys
from pathlib import Path
from itertools import product
from math import comb
import numpy as np
from sympy import Poly
from sympy.abc import x
p=61
Fcases={1:[1,1,50,3,0,2], 2:[1,3,12,3,0,1], 3:[3,1,51,7,0,1], 4:[7,12,37,18,0,2], 5:[1,57,42,2,47,19,1]}
key=int(sys.argv[1])
Path(f'verify-cover-gate-fast-{key}.tmp').write_text('')
F=Fcases[key]
even=len(F)==7
chi=[0 if not j else (1 if pow(j,(p-1)//2,p)==1 else -1) for j in range(p)]
C=[0 if n==0 else 1+chi[n] for n in range(p)]
assert chi[2]==-1
def evaluate(poly,X):return sum(c*pow(X,j,p) for j,c in enumerate(poly))%p
def hock(poly,a): # coefficient series of poly(a+t) computed by binomial transform
 return [sum(poly[j]*comb(j,k)*pow(a,j-k,p) for j in range(k,len(poly)))%p for k in range(len(poly))]
def mot(s):return next((i,c) for i,c in enumerate(s) if c%p)
def sqrtser(a,m):
 r=[m]
 for j in range(1,len(a)):
  r.append((a[j]-sum(r[k]*r[j-k] for k in range(1,j)))*pow(2*m,-1,p)%p)
 return r
pts=[(X,y) for X,y in product(range(p),repeat=2) if y*y%p==evaluate(F,X)]
if even:
 rev=(F[::-1]+[0]*12)[:12]
 sc=sqrtser(rev,1)
 design=np.array([[1,X,X*X%p,(y-X**3)%p,(X*y-X**4-sc[1]*X**3)%p] for X,y in pts],dtype=np.int32)
else:
 design=np.array([[1,X,X*X%p,y,X**3%p] for X,y in pts],dtype=np.int32)
Q=Poly(sum(c*x**j for j,c in enumerate(F)),x,modulus=p)
def factor(f):return f.sqf_list()[1]
def brfinite(A,B):
 G=Poly(sum(c*x**j for j,c in enumerate(A)),x,modulus=p)
 H=Poly(sum(c*x**j for j,c in enumerate(B)),x,modulus=p)
 if H.is_zero:
  return 2*sum(g.degree()-g.gcd(Q).degree() for g,m in factor(G) if m&1)
 D=G.gcd(H)
 assert D.degree() in (0,1)
 A0=G.exquo(D); B0=H.exquo(D); N=A0*A0-Q*B0*B0
 b=sum(g.degree() for g,m in factor(N) if m&1)
 if D.degree()==1 and not any(m&1 and g.gcd(D).degree()==1 for g,m in factor(N)):
  b+=2
 return b
def inf(A,B):
 if not even:
  # Pole weight and unit under s=x²/y at the odd model's infinity.
  terms=[(2*j,a*pow(F[-1],-j,p)%p) for j,a in enumerate(A) if a]
  terms += [(5,b*pow(F[-1],-2,p)%p) for b in B if b]
  return [max(terms)]
 ans=[]
 for sgn in [-1,1]:
  terms={j:a for j,a in enumerate(A)}
  for j,b in enumerate(B):
   for k,v in enumerate(sc):
    w=j+3-k;terms[w]=terms.get(w,0)+sgn*b*v
  ans.append(max((j,c%p) for j,c in terms.items() if c%p))
 return ans
def lift(o,c):return 1 if o&1 else 1+chi[c]
def at(A,B,X,y):
 if y:
  u=sqrtser((hock(F,X)+[0]*10)[:10],y)
  v=(hock(A,X)+[0]*10)[:10]
  w=hock(B,X)
  return mot([(v[j]+sum(b*u[j-k] for k,b in enumerate(w) if k<=j))%p for j in range(10)])
 # At a rational Weierstrass point s=y and x-X starts with s²/F'(X).
 # A(x) has even orders and B(x)y odd, so their first terms cannot cancel.
 d=mot(hock(F,X))[1]
 vals=[]
 for seq,odd in [(A,0),(B,1)]:
  h=hock(seq,X)
  if any(h):
   k,g=mot(h);vals.append((2*k+odd,g*pow(d,-k,p)%p))
 return min(vals)
L=np.array([2 if n==0 else 1+chi[n] for n in range(p)],dtype=np.int32)
tried=gate=branch2=best=hits=0
for k in range(5):
 for z in (1,2):
  pending=[]
  if even:
   lower=115
  elif k==3:
   lower=118
  else:
   leading=pow(F[-1],-[0,1,2,0,3][k],p)*z%p
   lower=119-1-chi[leading]
  for D in product(range(p),repeat=k):
   pending.append(D+(z,)+(0,)*(4-k))
   if len(pending)<16384:continue
   tried+=len(pending)
   V=np.array(pending,dtype=np.int32)
   totals=L[V@design.T%p].sum(axis=1)
   W=V[totals>=lower]
   with open(f'verify-cover-gate-fast-{key}.tmp','a') as o:
    for row in W:print(*row,file=o)
   pending=[]
  if pending:
   tried+=len(pending)
   V=np.array(pending,dtype=np.int32)
   W=V[L[V@design.T%p].sum(axis=1)>=lower]
   with open(f'verify-cover-gate-fast-{key}.tmp','a') as o:
    for row in W:print(*row,file=o)
assert tried==28153210
for l in open(f'verify-cover-gate-fast-{key}.tmp'):
 a,b,c,d,e=map(int,l.split())
 A=[a,b,c,(-d-e*sc[1])%p,-e%p] if even else [a,b,c,e]
 B=[d,e] if even else [d]
 g=inf(A,B)
 if not even:
  upper=119 # The matrix prefilter already included exact infinity lifts.
 else:
  upper=sum(lift(*j) for j in g)
  for X,y in pts:
   v=(evaluate(A,X)+evaluate(B,X)*y)%p
   upper+=2 if not v else 1+chi[v]
 if upper<119:continue
 gate+=1
 if sum(o&1 for o,c in g)+brfinite(A,B)!=2:continue
 branch2+=1
 count=sum(lift(*j) for j in g)+sum(lift(*at(A,B,X,y)) for X,y in pts)
 best=max(best,count)
 if count>=119:hits+=1;print('TARGET',count,a,b,c,d,e,flush=True)
print(key,tried,gate,branch2,best,hits,flush=True)
