import sys
from itertools import product
import struct
Q=25
def M0(a,b):return (a%5*(b%5)+2*(a//5)*(b//5))%5+5*((a%5*(b//5)+a//5*(b%5))%5)
M=[[M0(a,b) for b in range(Q)] for a in range(Q)]
A=[[(a%5+b%5)%5+5*((a//5+b//5)%5) for b in range(Q)] for a in range(Q)]
N=[(-a%5)%5+5*((-(a//5))%5) for a in range(Q)]
I=[0]+[M[a].index(1) for a in range(1,Q)]
S=sorted({M[a][a] for a in range(1,Q)})
def ev(f,x):
 a=0
 for c in f[::-1]:a=A[M[a][x]][c]
 return a
def sm(a):return (sum(v%5 for v in a)%5)+5*(sum(v//5 for v in a)%5)
def ptrim(a):
 a=list(a)
 while a and a[-1]==0:a.pop()
 return a
def pmul(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]=A[c[i+j]][M[x][y]]
 return ptrim(c)
def padd(a,b):
 c=[0]*max(len(a),len(b))
 for d in (a,b):
  for i,e in enumerate(d):c[i]=A[c[i]][e]
 return ptrim(c)
def pmod(a,b):
 a=ptrim(a)
 while len(a)>=len(b):
  s=M[N[a[-1]]][I[b[-1]]];d=len(a)-len(b)
  for i,x in enumerate(b):a[i+d]=A[a[i+d]][M[s][x]]
  a=ptrim(a)
 return a
def pad(a,n):return list(a)+[0]*(n-len(a))
def rref(a,n):
 a=[list(row) for row in a]
 row=0; piv=[]
 for col in range(n):
  j=next((i for i in range(row,len(a)) if a[i][col]),None)
  if j is None:continue
  a[j],a[row]=a[row],a[j]
  a[row]=[M[I[a[row][col]]][t] for t in a[row]]
  for j in range(len(a)):
   if j==row or not a[j][col]:continue
   c=N[a[j][col]]
   a[j]=[A[x][M[c][y]] for x,y in zip(a[j],a[row])]
  piv.append(col);row+=1
  if row==len(a): break
 return a,piv
def ker(eq,n):
 a,p=rref(eq,n)
 b=[]
 for j in range(n):
  if j in p:continue
  w=[0]*n;w[j]=1
  for i,k in enumerate(p):w[k]=N[a[i][j]]
  b.append(w)
 return b
def dot(a,b):return sm([M[x][y] for x,y in zip(a,b)])
from itertools import combinations_with_replacement
from math import comb

# F625 = F25(v), v² = u (or 2u) and u² = 2.
alt="--alternate" in sys.argv
ALL="--all" in sys.argv
quad=10 if alt else 5
center=2 if alt else 1
root=2 if alt else 5
ccoef=I[A[center][center]]
def ap(a,b):return A[a%25][b%25]+25*A[a//25][b//25]
def neg(a):return N[a%25]+25*N[a//25]
def mp(a,b):
 c,d=a%25,a//25;e,f=b%25,b//25
 return A[M[c][e]][M[quad][M[d][f]]]+25*A[M[c][f]][M[d][e]]
def exp(a,k):
 z=1
 while k:
  if k&1:z=mp(z,a)
  a=mp(a,a);k//=2
 return z
inv=[None]+[exp(a,623) for a in range(1,625)]
assert all(mp(i,inv[i])==1 for i in range(1,625))
sq={}
for a in range(625):sq.setdefault(mp(a,a),[]).append(a)
j=(-1,0)
points=[j]+[(x,y) for x in range(625) for y in sq.get(ap(exp(x,5),x),[])]
assert len(points)==526
P0=[p for p in points if p[0]<25 and p[1]<25]
assert len(P0)==46
def fr(p):
 x,y=p
 return p if x<0 else (exp(x,25),exp(y,25))
def hyp(p):
 x,y=p
 return x,neg(y)
def trans(p):
 x,y=p
 return p if x<0 else (ap(x,5),y)
def dil(p):
 x,y=p
 return p if x<0 else (mp(x,2),mp(y,5))
def rev(p):
 x,y=p
 if x<0:return (0,0)
 if not x:return j
 return inv[x],mp(y,exp(inv[x],3))
def pair(p,q):
 return tuple(sorted((p,q))) if q!=hyp(p) else ()
D0={pair(p,q) for p,q in combinations_with_replacement(P0,2)}
D0|={pair(p,fr(p)) for p in points if p not in P0}
assert len(D0)==1296
rem=D0.copy(); orbs=[]
while rem:
 p=min(rem); seen={p}; todo=[p]
 while todo:
  d=todo.pop()
  for g in (trans,dil,rev):
   if d:
    z=pair(*[g(e) for e in d])
   else:z=()
   assert z in D0,(d,z)
   if z not in seen:seen.add(z);todo.append(z)
 rem-=seen
 orbs.append((p,len(seen)))
print("Orbits",len(orbs), [n for d,n in orbs], flush=True)

def chart(p):
 x,y=p
 if x<0:return (0,0)
 if x==center:
  assert y in (root,N[root])
  return (-1 if y==root else -2,0)
 t=inv[ap(x,neg(center))]
 return t,mp(mp(y,exp(t,3)),inv[root])

# Model y²=x^6+3x^5+3x in the chart.
f=[0,ccoef,0,0,0,ccoef,1]
Y=[1]
for k in range(1,9):
 Y.append(M[3][A[{1:ccoef,5:ccoef}.get(k,0)][N[sm([M[Y[j]][Y[k-j]] for j in range(1,k)])]]])
points25=sorted(chart(p) for p in P0)
assert len(set(points25))==46 and all(x<0 or M[y][y]==ev(f,x) for x,y in points25)

def description(d):
 if not d:return [1],[],1,1,()
 pp=[chart(p) for p in d]
 fin=[(x,y) for x,y in pp if x>=0]
 u=[1]
 for x,y in fin:
  a,b=ap(0,neg(x)),1
  w=[0]*(len(u)+1)
  for j,c in enumerate(u):
   w[j]=ap(w[j],mp(c,a));w[j+1]=ap(w[j+1],c)
  u=w
 assert all(z<25 for z in u)
 if not fin:v=[]
 elif len(fin)==1:v=[fin[0][1]]
 else:
  (a,b),(c,d)=fin
  if a==c:
   assert b==d and b!=0
   sl=M[ev([ccoef,0,0,0,0,1],a)][I[M[2][b]]]
  else:sl=mp(ap(d,neg(b)),inv[ap(c,neg(a))])
  v=[ap(b,neg(mp(sl,a))),sl]
 assert all(z<25 for z in v)
 return u,ptrim(v),sum(x==-1 for x,y in pp),sum(x==-2 for x,y in pp),tuple(pp)

def lift2(u,v):
 F=pmod(f,pmul(u,u));r=len(u)-1
 for t0 in product(range(Q),repeat=r):
  w=padd(v,pmul(u,t0))
  if pmod(pmul(w,w),pmul(u,u))==F:return w
 raise ValueError((u,v))

def _series_pow(x,count,d):
 s=[[1]+[0]*d]
 for k in range(1,count):
  prev=s[-1]
  s.append([sm([M[x[i]][prev[j-i]] for i in range(j+1)]) for j in range(d+1)])
 return s
def _finite_eval(x,y,count,nb,order):
 if y:
  X=[x]+([1]+[0]*(order-1) if order else [])
  q=_series_pow(X,max(count,len(f)),order)
  fx=[sm([M[v][w[i]] for v,w in zip(f,q)]) for i in range(order+1)]
  Y0=[y]
  for i in range(1,order+1):
   r=sm([M[Y0[j]][Y0[i-j]] for j in range(1,i)])
   Y0.append(M[I[M[2][y]]][A[fx[i]][N[r]]])
 else:
  X=[x]+[0]*order
  if order>=2:X[2]=I[ev([ccoef,0,0,0,0,1],x)]
  if order>=4:
   # Here f''=0 in characteristic 5, so the t^4 coefficient is also zero.
   assert X[4]==0
  q=_series_pow(X,max(count,len(f)),order)
  Y0=[0]+([1]+[0]*(order-1) if order else [])
 return [power[order] for power in q[:count]]+[sm([M[q[j][i]][Y0[order-i]] for i in range(order+1)]) for j in range(nb)]

def extended(u,v,d1,d2,pp,k):
 r=len(u)-1;d=k*(1+max(d1,d2)+r); nd=d+1;nb=max(d-2,0)
 eq=[]
 # Remove simple ramified factors before Hensel lifting the rest.
 R=[1];U=u[:]
 for x,y in pp:
  if 0<=x<25 and y==0:
   fac=[N[x],1];assert pmod(U,fac)==[]
   # quotient by monic linear
   h=[U[-1]]
   for coef in U[-2:0:-1]:h.append(A[coef][M[x][h[-1]]])
   U=h[::-1];R=pmul(R,fac)
   for j in range(k):
    eq.append(_finite_eval(x,0,nd,nb,j))
 if len(U)>1:
  V0=U if k==1 else pmul(U,U)
  z=pmod(v,U);z=z if k==1 else lift2(U,z)
  cols=[]
  for j in range(nd+nb):
   h=([0]*j+[1]) if j<nd else [0]*(j-nd)+[N[c] for c in z]
   cols.append(pad(pmod(h,V0),k*(len(U)-1)))
  eq.extend(zip(*cols))
 for s,rr in [(1,d1),(4,d2)]:
  for p in range(k*(1+rr+r)+1,d+1):
   eq.append([int(p==j) for j in range(nd)]+[M[s][Y[3+j-p]] if 3+j>=p else 0 for j in range(nb)])
 bas=ker(eq,nd+nb);assert len(bas)==(7 if k==2 else 3),(u,v,pp,len(bas))
 evs=[]
 for x,y in points25:
  md=pp.count((x,y))
  if x<0:
   m=d1 if x==-1 else d2
   p=k*(1+m+r)
   s=1 if x==-1 else 4
   vec=[int(p==j) for j in range(nd)]+[M[s][Y[3+j-p]] if 3+j>=p else 0 for j in range(nb)]
  else:
   z=ev(u,x)
   if z:order=0
   else:
    deriv=ev([M[j%5][u[j]] for j in range(1,len(u))],x)
    mult=(1 if deriv else 2)*(1 if y else 2)
    order=k*(mult-md)
   vec=_finite_eval(x,y,nd,nb,order)
   # For k=2 the omitted leading denominator is always a square.
  evs.append([dot(vec,b) for b in bas])
 return bas,evs

def transformed(rows,inds):
 T,piv=rref([rows[i]+[int(j==h) for j in range(7)] for h,i in enumerate(inds)],7)
 assert piv==list(range(7))
 return [[dot(row,[T[k][7+j] for k in range(7)]) for j in range(7)] for row in rows]
def blocks(rows):
 for seed in range(50):
  from random import Random
  pool=list(range(len(rows)));Random(seed+947*alt).shuffle(pool); ans=[]
  for k in range(4):
   sub=[]
   for i in pool:
    if len(rref([rows[j] for j in sub]+[rows[i]],7)[1])>len(sub):sub.append(i)
    if len(sub)==7:break
   if len(sub)<7:break
   ans.append(sub);pool=[i for i in pool if i not in sub]
  if len(ans)==4:return ans
 raise ValueError("No four disjoint information sets")

if __name__=="__main__":
 import json
 if ALL:orbs=[(d,1) for d in sorted(D0)]
 with open("near86.bin","wb") as out,open("chart-data.json","w") as fj:
  data=[]
  for d,orb in orbs:
   u,v,d1,d2,pp=description(d)
   bas,rows=extended(u,v,d1,d2,pp,2)
   b=blocks(rows)
   data.append(dict(d=d,size=orb,u=u,v=v,d1=d1,d2=d2,points=points25,bb=bas,blocks=b,rows=rows))
   for s in b:
    r=transformed(rows,s)
    e=s+[j for j in range(len(rows)) if j not in s]
    out.write(bytes(c for j in e for c in r[j]))
  json.dump(data,fj,indent=1)
 print("All",len(orbs)*4,"information sets generated.")
