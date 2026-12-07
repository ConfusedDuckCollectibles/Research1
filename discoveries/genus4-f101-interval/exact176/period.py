import numpy as np
import sympy as S
import re
from math import gcd
from pathlib import Path
from flint import fmpz_mat
W=S.symbols('w')
def hmat():
 recs=re.split(r'&Hlattice \(#(\d+) <- #[^)]+\)\n',Path('catalogue.txt').read_text().split('&Gram')[0])
 for k,t in zip(recs[1::2],recs[2::2]):
  k=int(k)
  if k not in (15,17,24,25,28,29):continue
  H=S.zeros(4)
  for i,s in enumerate(t.strip().splitlines()[:4]):
   for j,v in enumerate(s.split()):
    H[i,j]=S.sympify(re.sub(r'(\d)w',r'\1*w',v))
    H[j,i]=H[i,j].subs(W,1-W)
  yield k,H
def symp(H,opt=0):
 reduce=(opt>=0)
 g=H.rows;O=S.eye(g)
 C=O.row_join(W*O)
 b=lambda x:x.expand().coeff(W,1)
 G=(C.subs(W,1-W).T*H*C).applyfunc(lambda p:S.rem(p.expand(),W**2-W+11,W))
 J=G.applyfunc(b)
 gr=lambda u,v:(u.T*J*v)[0]
 basis=[S.eye(2*g)[:,i] for i in range(2*g)]
 X=[];Y=[]
 def norm(z):
  d=(z.T*G*z)[0]
  return int(d)
 while basis:
  if reduce:
   M=S.Matrix.hstack(*basis)
   q=(M.T*G.applyfunc(lambda x:2*x.subs(W,0)+b(x))*M)
   _,U=fmpz_mat([[int(x) for x in row] for row in q.tolist()]).lll(transform=True,rep='gram')
   U=S.Matrix([[int(U[i,j]) for j in range(U.ncols())] for i in range(U.nrows())])
   M=M*U.T
   basis=[M[:,i] for i in range(M.cols)]
  # Choose a unit pairing with smallest total norm when available.
  pairs=sorted((norm(a)+norm(b),max(norm(a),norm(b)),i,j) for i,a in enumerate(basis)
            for j,b in enumerate(basis) if i<j and abs(gr(a,b))==1)
  if pairs:
   _,__,i,j=pairs[opt%len(pairs)]
   f=basis.pop(j);e=basis.pop(i)
   if gr(e,f)<0:f=-f
  else:
   e=basis.pop(0)
   cand=[gr(e,f) for f in basis]
   idx=next(i for i,x in enumerate(cand) if x)
   basis[0],basis[idx]=basis[idx],basis[0]
   for i in range(1,len(basis)):
    a,b=gr(e,basis[0]),gr(e,basis[i])
    if not b:continue
    aa,bb,d=S.gcdex(a,b)
    assert d>0
    f,h=basis[0],basis[i]
    basis[0]=aa*f+bb*h;basis[i]=(-b//d)*f+(a//d)*h
   f=basis.pop(0)
   if gr(e,f)<0:f=-f
  assert gr(e,f)==1
  # Select symplectic pair orientation giving a short first period.
  if norm(e)>norm(f):
   e,f=f,-e
  basis=[z-gr(e,z)*f+gr(f,z)*e for z in basis]
  X.append(e);Y.append(f)
 T=S.Matrix.hstack(*X,*Y)
 assert abs(T.det())==1
 assert T.T*J*T==S.BlockMatrix([[S.zeros(g),O],[-O,S.zeros(g)]]).as_explicit()
 return C*T,T
if __name__=='__main__':
 for k,H in hmat():
  o=(1+1j*np.sqrt(43))/2
  best=None
  for j in range(20):
   P,T=symp(H,j);P=np.array(P.subs(W,o),complex)
   tau=np.linalg.solve(P[:,:4],P[:,4:])
   lam=min(np.linalg.eigvalsh(tau.imag))
   if best is None or lam>best[0]:best=lam,j,tau,np.linalg.det(P[:,:4])
  print(k,best[0],best[1],best[3]); print(best[2].imag)
