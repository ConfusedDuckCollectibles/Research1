from el import *
from pathlib import Path
from itertools import product
def spectral(P,n,Q):
 # Local section coordinates, first two coefficients (three for removable poles).
 if Q is not None:
  n0=n+1
 else:n0=n
 mon=[(2*j,j,0)for j in range(n0//2+1)]+[(2*j+3,j,1)for j in range((n0-3)//2+1)]
 mon=sorted(mon)
 def val(x,y):
  return [mul(pow(x,i),y if a else 1)for e,i,a in mon]
 def series(p):
  if p is None:return [[int(e==n0),int(e==n0-1),int(e==n0-2)]for e,i,a in mon]
  x,y=p
  if y:
   y1=mul(mul(3,mul(x,x)),inv2(mul(2,y)));y2=mul(sub(mul(3,x),mul(y1,y1)),inv2(mul(2,y)))
   xx=[x,1,0];yy=[y,y1,y2]
  else:xx=[x,0,inv2(mul(3,mul(x,x)))];yy=[0,1,0]
  def mult(u,v):
   return [mul(u[0],v[0]),add(mul(u[0],v[1]),mul(u[1],v[0])),add(add(mul(u[0],v[2]),mul(u[1],v[1])),mul(u[2],v[0]))]
  xxp=[[1,0,0]]
  for i in range(n0//2):xxp.append(mult(xxp[-1],xx))
  return [mult(xxp[i],yy)if a else xxp[i]for e,i,a in mon]
 if Q is None:return [[r[:2]for r in series(p)]for p in P]
 a,b=Q;C=val(a,neg(b))
 ret=[]
 for p in P:
  Z=series(p)
  row=[[sub(z[j],mul(k,Z[0][j]))for j in range(3)]for z,k in zip(Z[1:],C[1:])]
  if p is None:ret.append([r[:2]for r in row]);continue
  x,y=p
  if x!=a:
   d=inv2(sub(x,a));d1=neg(mul(d,d))if y else 0
   ret.append([[mul(r[0],d),add(mul(r[1],d),mul(r[0],d1))]for r in row]);continue
  if not y:
   d=mul(3,mul(x,x))
   assert all(not r[0]for r in row)
   ret.append([[mul(r[1],d),mul(r[2],d)]for r in row]);continue
  if y==b:ret.append([r[:2]for r in row])
  else:
   assert all(not r[0]for r in row)
   ret.append([r[1:3]for r in row])
 return ret
def ker(rows,m):
 B=[]
 for r in rows:
  r=list(r)
  for j,b in B:
   if r[j]:r=[A[a][Fneg(M[r[j]][k])]for a,k in zip(r,b)]
  j=next((j for j,z in enumerate(r)if z),None)
  if j is None:continue
  v=inv[r[j]];r=[M[z][v]for z in r]
  B=[(k,[A[a][Fneg(M[b[j]][w])]for a,w in zip(b,r)])for k,b in B]
  B.append((j,r));B.sort()
 free=sorted(set(range(m))-{i for i,b in B})
 return tuple(tuple(1 if j==k else Fneg(r[k]) if (r:=next((r for p,r in B if p==j),None)) is not None else 0 for j in range(m))for k in free)
def bins(name,form,ids,X,Y,K,W,proj):
 nx,ny=len(X[0]),len(Y[0])
 with open(name,"wb")as f:
  def arr(z):
   s=list(z);f.write(struct.pack("<"+"H"*len(s),*s))
  arr([form,*ids,nx,ny,len(K),len(X)])
  arr(a for row in K for a in row)
  arr(a for v in X for z in v for a in z)
  arr(a for v in Y for z in v for a in z)
  arr(W)
  arr(proj)
def main(form):
 (m,n),c=F[form]
 q,z=quot(m,n,c);D=3 if form<2 else 6
 nx=m+1;ny=n+D
 H=[iP[flip(em(c,p))]for p in P]
 XT={};YT={}
 for ix,(a,b)in enumerate(q):
  if a not in XT:XT[a]=spectral(P,nx,R[a])
  if b not in YT:YT[b]=spectral(P,ny,R[b])
  X=XT[a];Y=YT[b]
  def restriction(ids):
   for j in ids:
    row=[mul(p[0],q[0])for p,q in product(X[H[j]],Y[j])]
    yield [x%25 for x in row]
    yield [x//25 for x in row]
  need=nx*D+ny+1
  Ka=ker(restriction(range(need)),nx*ny)
  assert len(Ka)==6,(form,ix,a,b,len(Ka))
  assert Ka==ker(restriction(range(len(P)-need,len(P))),nx*ny)
  bins(f"form{form}-{ix}.bin",form,(a,b),X,Y,Ka,H,[iP[None if p is None else tuple(pow(x,25)for x in p)]for p in P])
  print(form,ix,a,b,file=sys.stderr,flush=True)
if __name__=='__main__':main(int(sys.argv[1]))

