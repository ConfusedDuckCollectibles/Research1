from field import *
from ast import literal_eval
from collections import Counter
def ell(f):
 d,c,b,a=f
 def pl(*v):
  z=0
  for x in v:z=A[z][x]
  return z
 def pr(*v):
  z=1
  for x in v:z=M[z][x]
  return z
 def s(x,y):return A[x][N[y]]
 def add(P,Q):
  if P is None:return Q
  if Q is None:return P
  x,y=P;u,v=Q
  if x==u and y==N[v]:return None
  t=pr(s(v,y),I[s(u,x)]) if x!=u else pr(pl(pr(3,a,x,x),pr(2,b,x),c),I[pr(2,y)])
  r=s(pr(s(pr(t,t),b),I[a]),pl(x,u))
  return r,N[pl(y,pr(t,s(r,x)))]
 def proj(U):
  x,y=U
  return None if x is None else (M[x][x],y)
 return add,proj
def possible(P,Q,add):
 a={add(P,Q)} # swapping
 p,q=add(P,P),add(Q,Q)
 if p==q:a.add(p) # fixing both
 return a
sur=Counter()
for l in open('final'+str(mod)+'.txt'):
 if not l.startswith('REMAIN '):continue
 # repl log format is repr of fields separated with space.
 import re
 t=re.match(r'^REMAIN (\([^()]+\)) (\([^()]+\)) (\(\([^()]*\), \([^()]*\)\)) ',l)
 k,f,B=map(literal_eval,t.groups())
 ad,pro=ell(f)
 y,y1=roots[f[0]]
 E1=(0,y);E2=(0,y1);F1,F2=map(pro,B)
 p=possible(E1,E2,ad);q=possible(F1,F2,ad)
 c=p&q
 assert c=={None}
 print(k,f,B,'sign branch',p,'triple branch',q,'intersection',c,flush=True)
 sur['tested']+=1
 if c:sur['survive']+=1
print(sur)
assert sur['tested']==8 and sur['survive']==8
