from sections import *
from collections import Counter
def mono0(n):
 mon=sorted([(2*j,j,0)for j in range(n//2+1)]+[(2*j+3,j,1)for j in range((n-3)//2+1)])
 def prod(u,v):return [mul(u[0],v[0]),add(mul(u[0],v[1]),mul(u[1],v[0])),add(add(mul(u[0],v[2]),mul(u[1],v[1])),mul(u[2],v[0]))]
 def f(p):
  if p is None:return [[int(n-e==j)for j in range(3)]for e,a,b in mon]
  x,y=p
  if y:
   y1=mul(mul(3,mul(x,x)),inv2(mul(2,y)));y2=mul(sub(mul(3,x),mul(y1,y1)),inv2(mul(2,y)))
   xx=[x,1,0];yy=[y,y1,y2]
  else:xx=[x,0,inv2(mul(3,mul(x,x)))];yy=[0,1,0]
  xxp=[[1,0,0]]
  for i in range(n//2):xxp.append(prod(xxp[-1],xx))
  return [prod(xxp[a],yy)if b else xxp[a]for e,a,b in mon]
 return list(map(f,P))
def test(form,c):
 nX,nY=5,13
 H=[iP[flip(em(c,p))]for p in P]; X=mono0(nX);Y=mono0(nY)
 def restriction(ids):
  for j in ids:
   row=[mul(p[0],q[0])for p,q in product(X[H[j]],Y[j])]
   yield [x%25 for x in row];yield [x//25 for x in row]
 need=nX*9+nY+1
 K=ker(restriction(range(need)),nX*nY); assert len(K)==7 and K==ker(restriction(range(576-need,576)),nX*nY)
 with open('d7form'+str(form)+'.bin','wb')as f:
  def arr(x):
   z=list(x);f.write(struct.pack("<"+"H"*len(z),*z))
  arr([form,0,0,nX,nY,len(K),len(X)])
  arr(a for r in K for a in r)
  arr(a for r in X for z in r for a in z)
  arr(a for r in Y for z in r for a in z)
  arr(H)
  arr(iP[None if p is None else tuple(pow(x,25)for x in p)]for p in P)
 print('form',form,c)
if __name__=='__main__':
 for i,a in enumerate(sys.argv[1:]):test(i,tuple(map(int,a.split(','))))

