from field import *
from itertools import product
from collections import Counter
def sm(v):
 a=0
 for b in v:a=add[a][b]
 return a
def prod(*v):
 a=1
 for b in v:a=mul[a][b]
 return a
def conv(a,b):return [sm(mul[x][y] for j,x in enumerate(a) for k,y in enumerate(b) if j+k==i) for i in range(len(a)+len(b)-1)]
def norm(v):
 b=next((x for x in v if x),0)
 return tuple(mul[x][iv[b]] for x in v)
def reps():
 yield from ((1,a,b) for a,b in product(F,repeat=2))
 yield from ((0,1,a)for a in F)
 yield (0,0,1)
# X^3 Z - X^2 Y^2 - X^2 Z^2 + X Y^2 Z + X Z^3 + Y^4 - Y^2 Z^2.
mons=[(1,3,0,1),(4,2,2,0),(4,2,0,2),(1,1,2,1),(1,1,0,3),(1,0,4,0),(4,0,2,2)]
def rst(u,v):
 vec=list(zip(u,v));ss=[]
 for a,i,j,k in mons:
  s=[a]
  for z,n in zip(vec,(i,j,k)):
   for _ in range(n):s=conv(s,z)
  ss.append(s)
 return [sm(a)for a in zip(*ss)]
rows={norm(conv(w,w)):w for w in reps()}
assert len(rows)==651
hit=[]
for l in reps():
 i=next(i for i,x in enumerate(l) if x)
 dirs=[]
 for j in range(3):
  if j!=i:
   x=[0]*3;x[j]=1;x[i]=neg[l[j]];dirs.append(x)
 P=rst(*dirs)
 assert any(P)
 if norm(P) in rows:hit.append((l,rows[norm(P)]))
print('mod',mod,'bitangents',len(hit),hit)
# Independent test: a binary quartic is geometrically a square up to scale
# iff all projective root multiplicities are even. Every root then has
# degree <=2, so enumerate roots over F625; include infinity explicitly.
def evalv(p,x):
 t=0
 for a in reversed(p):t=A[M[t][x]][a]
 return t
def fac(p,x):
 q=[p[-1]]
 for b in p[-2:0:-1]:q.append(A[b][M[x][q[-1]]])
 assert A[p[0]][M[x][q[-1]]]==0
 return list(reversed(q))
hits=[]
for u in reps():
 j=next(i for i,x in enumerate(u) if x)
 a,b=[i for i in range(3)if i!=j]
 v=[0,0,0];w=v.copy();v[a]=w[b]=1;v[j]=neg[u[a]];w[j]=neg[u[b]]
 P=rst(v,w); D=P[:]
 while not D[-1]:D.pop()
 if (5-len(D))%2:continue
 for x in K:
  e=0
  while len(D)>1 and evalv(D,x)==0:
   D=fac(D,x);e+=1
  if e%2:break
  if len(D)==1:
   hits.append(u);break
print('independent',len(hits))
assert hits==[h[0]for h in hit]
