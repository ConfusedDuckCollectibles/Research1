"""Point-by-point cross-check of descended fiber matrices."""
from stable_data import *
from random import Random
rng=Random(61)
def dot(v,w):
 s=(0,0)
 for a,b in zip(v,w):s=a2(s,m2((a,0),b))
 return s
def polys_direct(x,y,a,b,v):
 u,w=sh(x,y,b)
 f,g=row(x,y),row(u,w)
 A,B=dot(v[:3],f[:3]),dot(v[3:],f[3:])
 C,D=dot(v[3:],g[3:]),dot(v[:3],g[:3])
 rat=not x[1] and not y[1]
 k=0
 for z in range(62):
  X,Y=(((z,0),(1,0)) if z<61 else ((1,0),(0,0))) if rat else (((z,1),(z,60)) if z<61 else ((1,0),(1,0)))
  q=(0,0)
  for w0,i in ((A,0),(B,1),(n2(C),2),(n2(D),3)):
   q=a2(q,m2(w0,m2(p2(X,3-i),p2(Y,i))))
  k+=q==(0,0)
 return k
def coeff_count(t):
 return int(t[0]==0)+sum((t[0]*z**3+t[1]*z*z+t[2]*z+t[3])%61==0 for z in range(61))
for k,(A,B,t) in enumerate(bases):
 ai=m(3*t);bi=m(3*t*t+A)
 a,b=m(-2*ai),m(ai*ai-4*bi)
 rows0=matrices(a,b); ps=[];seen=set()
 # Recompute Frobenius and test the xADD identities directly.
 for x in els:
  if x==(0,0):continue
  q=a2(a2(p2(x,3),m2((a,0),p2(x,2))),m2((b,0),x))
  for y in roots.get(q,[]):
   if (x,y) in seen:continue
   Q=sh(x,y,b); xp,yp=Q
   assert m2(x,xp)==(b,0)
   assert a2(m2(yp,p2(x,2)),m2((b,0),y))==(0,0)
   if (x[1] or y[1]) and (p2(x,61),p2(y,61))!=Q:continue
   seen.update(((x,y),Q));ps.append((x,y))
 assert len(ps)==73
 for v in [[int(i==j) for i in range(6)] for j in range(6)]+[[rng.randrange(61) for _ in range(6)] for _ in range(8)]:
  for i,((x,y),cov) in enumerate(zip(ps,rows0)):
   t=[sum(v[j]*cov[j][h] for j in range(6))%61 for h in range(4)]
   assert polys_direct(x,y,a,b,v)==coeff_count(t),(i,v)
 print('direct fiber basis checks passed',k)
