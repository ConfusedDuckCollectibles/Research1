from field import *
def alpha(t,a,Ar,Mm):
 return Ar[Mm[t][Ar[Mm[t][t]][a[0]]]][a[1]]
def points(eq,V,Ar,Mm,R):
 return [(x,y) for x in V for y in R[alpha(x,eq,Ar,Mm)]]+[(None,None)]
def earth(eq):
 aa,bb=eq
 for t in F:
  if alpha(t,eq,add,mul)==0 and add[mul[3][mul[t][t]]][aa]==0:return False
 return True
def curves():
 for eq in product(F,repeat=2):
  if not earth(eq):continue
  if any((mul[eq[0]][powr(u,4)],mul[eq[1]][powr(u,6)])<eq for u in range(1,25)):continue
  p=points(eq,F,add,mul,rr)
  if len(p)==32:yield eq,p
def ell(eq,Ar,Mm,Ii,Nn):
 a,b=eq
 def sub(x,y):return Ar[x][Nn[y]]
 def pr(*v):
  r=1
  for x in v:r=Mm[r][x]
  return r
 def qu(x,y):return pr(x,Ii[y])
 def der(x):return Ar[pr(3,x,x)][a]
 def line(P,Q):
  x,y=P; u,v=Q
  if x is None or u is None:
   return ('v',u if x is None else x)
  if x==u and y==Nn[v]:return ('v',x)
  s=qu(sub(v,y),sub(u,x)) if x!=u else qu(der(x),pr(2,y))
  return ('l',s,sub(y,pr(s,x)))
 def addition(P,Q):
  if P[0] is None:return Q
  if Q[0] is None:return P
  l=line(P,Q)
  if l[0]=='v':return None,None
  _,m,d=l; r=sub(sub(pr(m,m),P[0]),Q[0])
  return r,Nn[Ar[pr(m,r)][d]]
 def cval(l,x,y):
  if x is None:return 0 # use common leading coefficient directly at infinity
  return sub(x,l[1]) if l[0]=='v' else sub(y,Ar[pr(l[1],x)][l[2]])
 def at(l,h,P):
  x,y=P
  if x is None:
   assert l[0]==h[0]
   return 1
  c,d=cval(l,x,y),cval(h,x,y)
  if c and d:return qu(c,d)
  assert not c and not d
  if not y: assert l[0]==h[0]=='l'
  if not y:return 1
  j=qu(der(x),pr(2,y))
  return qu(1 if l[0]=='v' else sub(j,l[1]),1 if h[0]=='v' else sub(j,h[1]))
 def cover(P,Q,T):
  PP=addition(P,T); QQ=addition(Q,T)
  assert addition(P,Q)==addition(PP,QQ)
  l,h=line(P,Q),line(PP,QQ)
  return (l,h,{P,Q,PP,QQ})
 return addition,at,cover
def powerM(x,p):
 r=1
 while p:
  if p&1:r=M[r][x]
  p//=2;x=M[x][x]
 return r
f25=[powerM(x,25) for x in K]
def frob(x):
 return (None,None) if x[0] is None else (f25[x[0]],f25[x[1]])

