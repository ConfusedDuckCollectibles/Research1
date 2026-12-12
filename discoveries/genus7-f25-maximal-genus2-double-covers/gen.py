from itertools import product
from collections import Counter
import random
q=25
def mod(a):return a%5
def neg(a):return ((-a%5)%5 if a<5 else (-(a%5))%5+5*((-(a//5))%5))
def add(a,b):return (a%5+b%5)%5+5*((a//5+b//5)%5)
def mul(a,b):
 x,y=a%5,a//5;u,v=b%5,b//5
 return (x*u+2*y*v)%5+5*((x*v+y*u)%5)
A=[[add(a,b) for b in range(q)]for a in range(q)]
M=[[mul(a,b) for b in range(q)]for a in range(q)]
def power(a,n):
 r=1
 while n:
  if n&1:r=M[r][a]
  n//=2;a=M[a][a]
 return r
def inv(a):
 assert a
 return power(a,23)
def sub(a,b):return A[a][neg(b)]
def tr(a):
 a=list(a)
 while a and not a[-1]:a.pop()
 return tuple(a)
def Plus(a,b):
 return tr(A[a[i] if i<len(a) else 0][b[i] if i<len(b) else 0] for i in range(max(len(a),len(b))))
def Neg(a):return tuple(map(neg,a))
def Minus(a,b):return Plus(a,Neg(b))
def Scal(a,b):return tr(M[x][b] for x in a)
def Dot(a,b):
 c=[0]*(len(a)+len(b))
 for i,u in enumerate(a):
  for j,v in enumerate(b):c[i+j]=A[c[i+j]][M[u][v]]
 return tr(c)
def rem(a,b):
 assert b
 z=inv(b[-1]);a=tr(a)
 while len(a)>=len(b):
  i=len(a)-len(b);a=Minus(a,(0,)*i+Scal(b,M[a[-1]][z]))
 return a
def quo(a,b):
 u=[0]*max(0,len(a)-len(b)+1); z=inv(b[-1]);a=tr(a)
 while len(a)>=len(b):
  i=len(a)-len(b);u[i]=M[a[-1]][z];a=Minus(a,(0,)*i+Scal(b,u[i]))
 assert not a,(a,b)
 return tr(u)
def Ev(p,x):
 z=0
 for u in reversed(p):z=A[M[z][x]][u]
 return z
def gcd(a,b):
 while b:a,b=b,rem(a,b)
 return Scal(a,inv(a[-1]))
def inverse(a,b):
 r,s=a,b;t,u=(1,),()
 while s:
  v=rem(r,s);w=quo(Minus(r,v),s)
  r,s=s,v;t,u=u,Minus(t,Dot(w,u))
 assert len(r)==1
 return rem(Scal(t,inv(r[0])),b)
def lin(x):return (neg(x),1)
eta=next(a for a in range(1,q) if power(a,12)!=1)
F=(0,neg(eta),0,0,0,eta)
vpoints=[(x,y) for x,y in product(range(q),repeat=2) if M[y][y]==Ev(F,x)]
assert len(vpoints)==45
vpoints=[None]+vpoints
D=[]
for d in range(3):
 for low in product(range(q),repeat=d):
  u=low+(1,)
  for vv in product(range(q),repeat=d):
   v=tr(vv)
   if not rem(Minus(Dot(v,v),F),u):D.append((u,v))
assert len(D)==1296,len(D)
idx={Z:i for i,Z in enumerate(D)}
def sqrt(z):return next(a for a in range(q) if M[a][a]==z)
def root_of_K(u):
 return Ev(u,0)==0
def change(UV,t):
 u,v=UV;d=len(u)-1
 if t==3:return u,Neg(v)
 if not d:return u,v
 if t in (0,1):
  alpha=1 if t==0 else 2
  beta=1 if t==0 else 0
  Q=(M[inv(alpha)][neg(beta)],inv(alpha))
  def subst(f):
   r=()
   for a in reversed(f):r=Plus(Dot(r,Q),tr([a]))
   return r
  g=subst(u);return Scal(g,inv(g[-1])),Scal(subst(v),sqrt(alpha))
 assert t==2
 w=u
 if len(w)>1 and not w[0]:w=quo(w,(0,1)) # x=0 Weierstrass, multiplicity <=1
 k=len(w)-1
 g=Scal(w[::-1],inv(w[0]))
 if not k:return (((0,1),()) if d%2 else ((1,),()))
 r=tuple(reversed(v))
 # v(1/z) z^3 times sqrt(-1), since v degree <=1
 V=rem(Scal((0,)*(4-len(v))+r,sqrt(4)),g) if v else ()
 if d%2:
  # add g(infinity)-infinity = (0,0)-infinity by CRT
  V=Plus(V,Scal(g,M[neg(Ev(V,0))][inv(g[0])]))
  g=Dot(g,(0,1))
 return g,V
def pt(P,t):
 if t==3:return (P[0],neg(P[1])) if P else None
 if t==2:
  if P is None:return (0,0)
  if P[0]==0:return None
  i=inv(P[0]);return i,M[M[sqrt(4)][P[1]]][power(i,3)]
 if P is None:return None
 x,y=P
 if t==0:return A[x][1],y
 return M[x][2], M[sqrt(2)][y]
mp=[[idx[change(d,t)] for d in D]for t in range(4)]
mi={u:i for i,u in enumerate(vpoints)}
P=[[mi[pt(p,t)]for p in vpoints]for t in range(4)]
for p in mp+P:assert sorted(p)==list(range(len(p)))
seen=set();O=[]
for j in range(len(D)*46):
 if j in seen:continue
 pairs=[j];seen.add(j)
 for z in pairs:
  x,y=divmod(z,46)
  for t in range(4):
   zz=46*mp[t][x]+P[t][y]
   if zz not in seen:pairs.append(zz);seen.add(zz)
 O.append((j,len(pairs)))
assert sum(r for j,r in O)==46*1296
def yseries(x,y,n):
 out=[y]
 for j in range(1,n+1):
  rhs=0 if j not in (1,5) else F[j]
  for k in range(1,j):rhs=sub(rhs,M[out[k]][out[j-k]])
  out.append(M[rhs][inv(M[2][y])])
 return out
def Tay(p,x,n):
 from math import comb
 z=0
 for i in range(n,len(p)):
  z=A[z][M[M[p[i]][comb(i,n)%5]][power(x,i-n)]]
 return z
def local(aa,bb,u,v,UW,UO,x,y):
 if x is None:
  raise RuntimeError()
 isW=y==0 and Ev(UW,x)==0
 m=0;u0=UO
 while len(u0)>1 and Ev(u0,x)==0:
  m+=1;u0=quo(u0,lin(x))
 z=Ev(aa,x)
 if y:z=A[z][M[Ev(bb,x)][y]]
 if isW:return M[z][M[F[1]][inv(M[power(Ev(UO,x),2)][Ev(quo(UW,lin(x)),x)])]]
 den=M[power(Ev(u0,x),2)][Ev(UW,x)]
 if m and y!=Ev(v,x):
  s=yseries(x,y,2*m)
  def coeff(j):
   z=Tay(aa,x,j)
   for i in range(j+1):z=A[z][M[Tay(bb,x,i)][s[j-i]]]
   return z
  assert all(coeff(i)==0 for i in range(2*m)),(u,v,x,y,aa,bb)
  z=coeff(2*m)
 return M[z][inv(den)]
def bases(u,v):
 d=len(u)-1
 UW=gcd(u,F);UO=quo(u,UW);U=Dot(UO,UO);o=len(UO)-1;m=2*o+len(UW)-1
 R=()
 if o:
  R=Plus(v,Dot(UO,rem(Dot(quo(Minus(F,Dot(v,v)),UO),inverse(Scal(v,2),UO)),UO)))
  assert rem(Minus(F,Dot(R,R)),U)==()
 aa=[((0,)*i+U,()) for i in range(5-o)]
 aa.extend([(rem((0,)*i+R,U), (0,)*i+(1,)) if R else ((),(0,)*i+(1,)) for i in range(2+o)])
 assert len(aa)==7
 evs=[]
 for point in vpoints:
  if point is None:
   evs.append([M[a0[4+o] if len(a0)>4+o else 0][power(eta,(d-4)%24)] for a0,b0 in aa])
  else:evs.append([local(a0,b0,u,v,UW,UO,*point) for a0,b0 in aa])
 return aa,evs
