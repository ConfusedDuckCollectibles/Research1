from twoell import *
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

class Inv:
 def __getitem__(self,a):return inv(a)
class Neg:
 def __getitem__(self,a):
  x,y,z=vec(a);return p(neg[x],neg[y],neg[z])
