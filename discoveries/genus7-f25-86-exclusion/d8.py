from sevenlib import *
from pathlib import Path
import sys,struct

# Shared variable parameter t=-x/y at infinity and x-x(P) elsewhere;
# E(F625) has odd order, so no affine point has y=0.
def mono(P,n,K):
 if P is None:
  return [[mul((4 if j else 1),1 if k==n-o else neg(mul(aa,(i+j)%5)) if k==n-o+4 else 0)
           for k in range(K)] for o,i,j in mon(n)]
 x,y=P;assert y
 X=([x,1]+[0]*K)[:K];Y=[y]
 rhs=[add(add(pw(x,3),mul(aa,x)),bb),add(mul(3,sq(x)),aa),mul(3,x),1]
 for j in range(1,K):
  Y.append(div(sub(rhs[j] if j<4 else 0,sf(mul(Y[i],Y[j-i]) for i in range(1,j))),mul(2,y)))
 V=[[1]+[0]*(K-1)]
 for _ in range(n//2):V.append(jprod(V[-1],X,K))
 return [jprod(V[i],Y,K) if j else V[i] for o,i,j in mon(n)]

def tm(n,p):
 if n<0:return pn(tm(-n,p))
 s=None
 while n:
  if n&1:s=ps(s,p)
  n//=2;p=ps(p,p)
 return s
def em(p,a,b):return ps(tm(a,p),tm(b,w(p)))

FORMS=[(4,4,[(1,0)]),(9,16,[(-1,1),(1,1)]),(9,16,[(0,-1),(2,-1)]),
       (12,30,[(-3,1),(-2,1),(0,1)]),(12,30,[(-2,-1),(-1,-1),(1,-1)])]
# Cross terms 1, 2w, 2 conjugate(w), -5+3w, conjugate(-5+3w).
def output(j):
 nx,ny,forms=FORMS[j]; count=len(forms); K=count+3
 E=E2+[P for P in E4 if P not in E2];ii={p:i for i,p in enumerate(E)}
 assert len(E)==595
 X=[mono(P,nx,K) for P in E];Y=[mono(P,ny,K) for P in E]
 B=[[ii[pn(em(Q,a,b))] for a,b in forms] for Q in E]
 def restriction(qs):
  rs=[]
  for t in qs:
   for s in B[t]:
    r=[mul(x[0],y[0]) for x,y in product(X[s],Y[t])]
    rs.extend([[(v%25) for v in r],[(v//25) for v in r]])
  return rs
 # Degree bound max 12*11+30, so these are sufficient and disjoint.
 need=max(nx*(a*a+a*b+5*b*b)+ny for a,b in forms)+1
 kk=kernel(restriction(range(need)))
 assert len(kk)==8,(j,len(kk))
 assert kk==kernel(restriction(range(595-need,595)))
 def omega(P):return 1 if P is None else inv(mul(2,P[1]))
 path=Path(f'deight{j}.bin')
 with path.open('wb') as f:
  def arr(ar):
   w=list(ar);f.write(struct.pack('<'+'H'*len(w),*w))
  arr([nx,ny,count,K,595])
  arr(v for row in kk for v in row)
  arr(v for s in X for row in s for v in row)
  arr(v for s in Y for row in s for v in row)
  arr(v for row in B for v in row)
  arr(omega(P) for P in E[:35])
  arr(a%5 for a,b in forms)
  arr(ii[None if P is None else (pw(P[0],25),pw(P[1],25))] for P in E)
 print(path,nx,ny,forms,need,'target',len(kk),flush=True)
for j in map(int,sys.argv[1:]):output(j)

