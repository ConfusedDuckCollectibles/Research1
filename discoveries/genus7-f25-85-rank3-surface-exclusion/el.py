exec(open("base.py").read())
from functools import lru_cache
from collections import deque
import sys,json,struct
nq,add,neg,mul=field(2,eta)
def pow(x,n):return pw(x,n,mul)
def inv2(x):assert x;return pow(x,nq-2)
def sub(x,y):return add(x,neg(y))
ff=[add(pow(x,3),1) for x in range(nq)]
R=[None]+ec(1,Fmul,Fadd,25)
P=R+[p for p in ec(1,mul,add,nq) if max(p)>=25]
assert len(R)==36 and len(P)==576
iP={p:i for i,p in enumerate(P)}; iR={p:i for i,p in enumerate(R)}
def flip(p):return (p[0],neg(p[1])) if p is not None else None
def addp(p,q):
 if p is None:return q
 if q is None:return p
 x,y=p;u,v=q
 if x==u and (y!=v or not y):return None
 m=mul(sub(v,y),inv2(sub(u,x))) if x!=u else mul(mul(3,mul(x,x)),inv2(mul(2,y)))
 z=sub(mul(m,m),add(x,u));return z,sub(mul(m,sub(x,z)),y)
def tm(k,p):
 if k<0:return flip(tm(-k,p))
 z=None
 while k:
  if k&1:z=addp(z,p)
  p=addp(p,p);k//=2
 return z
def W(p):return None if p is None else (mul(omega,p[0]),p[1])
def J5(p):return None if p is None else tuple(pow(x,5) for x in p)
def V2(p,r,b):
 if p is None or p==(r,0):return None
 x,y=p;x=sub(x,r)
 z=add(add(x,mul(3,r)),mul(mul(3,mul(r,r)),inv2(x)))
 v=mul(y,sub(1,mul(mul(3,mul(r,r)),inv2(mul(x,x)))))
 return mul(sub(z,mul(2,r)),inv2(mul(b,b))),mul(v,inv2(pow(b,3)))
def tarm(p):
 z=addp(p,J5(p));return addp(z,tm(2,W(z)))
targets=[tarm(p) for p in P]
K=[]
for r in range(25):
 if ff[r]:continue
 for b in range(1,25):
  if pow(b,6)!=2:continue
  hits=[p for p in R if tm(3,V2(p,r,b))!=tarm(p)]
  if hits:continue
  V=[V2(p,r,b) for p in P]
  if all(tm(3,v)==z for v,z in zip(V,targets)):K.append((r,b,V))
assert len(K)==1,K
r,bb,E4=K[0]
print('generator',[r,bb],file=sys.stderr,flush=True)
Q=tuple([P,list(map(W,P)),list(map(lambda p:W(J5(p)),P)),E4])
def em(co,p):
 i=iP[p];q=None
 for a,A in zip(co,Q):q=addp(q,tm(int(a),A[i]))
 return q
def cc(co):
 # Conjugation of O basis.
 a,b,c,d=co
 return (a-b,-b,-c,-d)
# conjugate(e4)= -e4 (its trace is zero); conjugate(wj)=-wj.
F=[((3,3),(-2,-1,0,0)),((3,3),(-2,-2,-1,2)),((3,4),(-3,-3,-1,2)),((3,4),(-2,-3,-2,3))]
def quot(m,n,c):
 im=set()
 for p in R:
  for q in R:
   a=addp(tm(m,p),flip(em(c,q)))
   b=addp(flip(em(cc(c),p)),tm(n,q))
   im.add((iR[a],iR[b]))
 unseen={(i,j) for i in range(36)for j in range(36)}
 reps=[]; qr=[[iR[addp(a,b)] for b in R]for a in R]
 while unseen:
  i,j=min(unseen)
  z={(qr[i][v],qr[j][w])for v,w in im}
  assert z<=unseen
  unseen-=z;reps.append((i,j))
 assert len(reps)*len(im)==1296
 return reps,len(im)
if __name__=='__main__':
 for i,((m,n),c) in enumerate(F):
  q,l=quot(m,n,c);print('classes',i,m,n,c,l,len(q),q)

