from sevenlib import *
import sys
from pathlib import Path
from collections import Counter

def times(n,p):
 r=None
 for _ in range(n):r=ps(r,p)
 return r

def plus(x,y):return [add(a,b) for a,b in zip(x,y)]
def scale(c,x):return [mul(c,a) for a in x]
def minus(x,y):return plus(x,scale(4,y))
def jfdiv(a,b):
 assert b[0]
 out=[]
 for k in range(len(a)):
  z=sub(a[k],sf(mul(b[j],out[k-j]) for j in range(1,k+1)))
  out.append(div(z,b[0]))
 return out

def getxy(P):
 x,y=P
 assert y
 q1=div(add(mul(3,sq(x)),aa),mul(2,y))
 q2=div(sub(mul(3,x),sq(q1)),mul(2,y))
 q3=div(sub(1,mul(2,mul(q1,q2))),mul(2,y))
 return [x,1,0,0],[y,q1,q2,q3]

def twistvals(P,n,T,d):
 if T is None:return vals(P,n,d)
 X0,Y0=T
 b=vals(P,n-1,d)
 if P is None:
  assert n-2>=d
  return b+[[0]*d]
 X,Y=getxy(P)
 if P==T:
  return [[0]+z[:-1] for z in b]+[plus(Y[:d],[Y0]+[0]*(d-1))]
 if P==pn(T):
  numerator=plus(plus(jprod(X,X,4),scale(X0,X)),[add(sq(X0),aa),0,0,0])
  den=minus(Y,[Y0,0,0,0])
  extra=jfdiv(numerator,den)[:d]
 else:
  extra=jfdiv(plus(Y,[Y0,0,0,0]),minus(X,[X0,0,0,0]))[:d]
 return b+[extra]

def vmap(P,j):
 if j==0:return w(P)
 if j==1:return ps(P,pn(w(P)))
 if j==2:return ps(P,w(P))
 if j==3:return ps(P,ps(P,pn(w(P))))
 raise AssertionError(j)

T7=next(t for t in E2 if t is not None and times(7,t) is None)
sigma=[j for j,p in enumerate(E2) if times(5,p) is None]
assert len(sigma)==5
for typ,ii in product(range(4),range(4)):
 if any(q.isdecimal() for q in sys.argv[1:]) and typ not in [int(q) for q in sys.argv[1:] if q.isdecimal()]:continue
 T=times(ii,T7)
 nx,ny,jj=(5,8,[typ]) if typ<2 else (8,17,[typ,typ-2])
 assert ny>=8
 cc=lambda Q:[pn(vmap(Q,j)) for j in jj]
 def row(P,Q,k=0,h=0):
  return [mul(x[k],y[h]) for x,y in product(vals(P,nx,4 if k else 1),
                                         twistvals(Q,ny,T,4 if h else 1))]
 def restriction(Qs):
  rows=[]
  for Q in Qs:
   for P in cc(Q):
    z=row(P,Q);rows.extend([[v%25 for v in z],[v//25 for v in z]])
  return rows
 # Degree of envelope on G_v is nx*deg(v)+ny, at most 73.
 base=kernel(restriction(E4[1:91]))
 assert len(base)==7,(typ,ii,len(base))
 assert base==kernel(restriction(E4[-94:])),(typ,ii)
 pf=Path(f'seven-{typ}-{ii}.bin')
 flat=[]
 direct_checks=0
 for P,Q in product(E2,repeat=2):
  k=cc(Q).count(P)
  for x,y in [(k,0),(k+1,0),(k,1),(k+2,0),(k+1,1),(k,2)]:
   rr=row(P,Q,x,y) if x<4 else [0]*(nx*ny)
   flat.extend(dot(rr,v) for v in base)
  assert any(flat[-42:-35])
  if 'audit' in sys.argv:
   r0,rp,rq=(flat[-42+i:-35+i] for i in (0,7,14))
   X=vals(P,nx,4);Y=twistvals(Q,ny,T,4)
   for t in (1,2,3,5):
    Xorb=[[mul(y,pw(t,i)) for i,y in enumerate(v)] for v in Y]
    arc=[jprod(a,b,k+2) for a,b in product(X,Xorb)]
    L=[[a[i] for a in arc] for i in (k,k+1)]
    ralt=[[dot(v,z) for z in base] for v in L]
    if not any(ralt[0]):continue
    assert len(kernel([r0,ralt[0]]))==6
    assert kernel([r0,rp,rq])==kernel([ralt[0],rp,ralt[1]])
    direct_checks+=1
    break
   else:raise AssertionError((P,Q,k))
 with pf.open('wb') as f:f.write(bytes(sigma+flat))
 print(pf,nx,ny,ii,T,len(flat),'directional checks',direct_checks,flush=True)
 if 'tangent' in sys.argv:
  hits=Path(f'seven-{typ}-{ii}.hits').read_text().splitlines()
  num=Counter()
  for line in hits:
   a=list(map(int,line.split()));P,Q=E2[a[0]//35],E2[a[0]%35];b=a[2:];k=cc(Q).count(P)
   pix=a[0]*42
   leading=flat[pix:pix+7]
   assert all(not dot(b,flat[pix+i:pix+i+7]) for i in (0,7,14))
   def val5(P,n):
    if P is None:
     # x=t^-2 (1-aa*t^4+...), y=-t^-3 (1-aa*t^4+...), t=-x/y
     return [[mul((4 if y else 1),1 if j==n-o else add(0,neg(mul(aa,(i+y)%5))) if j==n-o+4 else 0)
              for j in range(5)] for o,i,y in mon(n)]
    X,Y=getxy(P);X.append(0)
    # From y(t)^2 = x(t)^3+aa*x(t)+bb with x=x0+t.
    Y.append(div(neg(add(mul(2,mul(Y[1],Y[3])),sq(Y[2]))),mul(2,Y[0])))
    V=[[1,0,0,0,0]]
    for i in range(1,n//2+1):V.append(jprod(V[-1],X,5))
    return [jprod(V[i],Y,5) if y else V[i] for _,i,y in mon(n)]
   def twist5(P,n,T):
    if T is None:return val5(P,n)
    V=val5(P,n-1)
    if P is None:return V+[[0]*5]
    X0,Y0=T;x,y=P
    Y=val5(P,3)[-1] # mon(3) ending in y
    X=[x,1,0,0,0]
    if P==T:return [[0]+z[:-1] for z in V]+[plus(Y,[Y0,0,0,0,0])]
    if P==pn(T):
     V.append(jfdiv(plus(plus(jprod(X,X,5),scale(X0,X)),[add(sq(X0),aa),0,0,0,0]),minus(Y,[Y0,0,0,0,0])))
    else:
     V.append(jfdiv(plus(Y,[Y0,0,0,0,0]),minus(X,[X0,0,0,0,0])))
    return V
   X=val5(P,nx);Y=twist5(Q,ny,T)
   cs={}
   for t in range(25):
    Yr=[[mul(y,pw(t,i)) for i,y in enumerate(v)] for v in Y]
    arc=[jprod(x,y,k+3) for x,y in product(X,Yr)]
    L=[dot(z,[v[k] for v in arc]) for z in base]
    if not any(L):continue
    ix=next(i for i,c in enumerate(leading) if c)
    u=div(L[ix],leading[ix]);assert u and L==scale(u,leading)
    L2=[dot(z,[v[k+2] for v in arc]) for z in base]
    cs[t]=div(dot(b,L2),u)
   assert 0 in cs and len(cs)>=23
   assert cs[0]==dot(b,[dot(z,[mul(x[k+2],y[0]) for x,y in product(X,Y)]) for z in base])
   aa0=cs.pop(0);t,u=list(cs)[:2]
   v,z=div(sub(cs[t],aa0),t),div(sub(cs[u],aa0),u)
   cc0=div(sub(v,z),sub(t,u));bb0=sub(v,mul(t,cc0))
   assert all(add(aa0,add(mul(bb0,s),mul(cc0,sq(s))))==v for s,v in cs.items())
   dis=sub(sq(bb0),mul(4,mul(aa0,cc0)));cls='degenerate' if dis==0 else 'split' if dis in {sq(v) for v in range(25)} else 'nonsplit'
   num[a[1],cls]+=1
   print('hit',typ,ii,a[0],a[1],cls,aa0,bb0,cc0,*b)
  print('tangents',typ,ii,sorted(num.items()),flush=True)

