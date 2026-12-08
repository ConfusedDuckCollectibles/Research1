from ellmiller import *
from collections import Counter
from functools import lru_cache
N3=15625
F3=range(N3)
def vec(s):return s%25,s//25%25,s//625
def p(x,y,z):return x+25*y+625*z
def plus(a,b):
 x,y,z=vec(a);u,v,w=vec(b)
 return p(add[x][u],add[y][v],add[z][w])
def prod(a,b):
 x,y,z=vec(a);u,v,w=vec(b)
 m=mul;d=add
 return p(d[m[x][u]][m[gn][d[m[y][w]][m[z][v]]]],d[d[m[x][v]][m[y][u]]][m[gn][m[z][w]]],d[d[m[x][w]][m[y][v]]][m[z][u]])
class tab:
 def __init__(self,f,b=None):self.f=f;self.b=b
 def __getitem__(self,a):return tab(self.f,a) if self.b is None else self.f(self.b,a)
def pw(a,v):
 s=1
 while v:
  if v&1:s=prod(s,a)
  a=prod(a,a);v//=2
 return s
@lru_cache(None)
def inv(a):return pw(a,15623) if a else 0
sqrts=[[] for i in F3];r3=[0]*N3
for i in F3:
 j=prod(i,i);sqrts[j].append(i);r3[prod(i,j)]+=1
A3,M3=tab(plus),tab(prod)
f=(1,4,0,1); qy=(None,1)
phi,ln,val,proj=over(F,add,mul,iv,neg,rr)(f)
Q=proj(qy,None,neg[1])[0]
def trip(s):
 t,l=ln(s,s)
 if t is None:return s,(l,)
 u,k=ln(t,s);return u,(l,k)
S=[(x,y) for x in F for y in rr[phi(x)]]
candidates=[]
for s in S:
 u,L=trip(s)
 if u!=Q:continue
 vs=val(qy,L,curve_points(f))
 if 2+3*sum(v in cube for v in vs if v is not None)!=50:continue
 vs=over(K,A,M,I,N,roots)(f)[2](qy,L,curve_points(f,K,M,A,roots))
 if 2+sum(root_count[v] for v in vs if v is not None)!=710:continue
 vs=over(F3,A3,M3,tab(None),tab(None),sqrts) if False else None
 class Inv:
  def __getitem__(self,a):return inv(a)
 class Neg:
  def __getitem__(self,a):
   x,y,z=vec(a);return p(neg[x],neg[y],neg[z])
 vv=over(F3,A3,M3,Inv(),Neg(),sqrts)(f)[2](qy,L,curve_points(f,F3,M3,A3,sqrts))
 tot=2+sum(r3[v] for v in vv if v is not None)
 print('field',mod,'generator',gn,'S',s,'lines',L,'X3',tot,'expected',14690,flush=True)
