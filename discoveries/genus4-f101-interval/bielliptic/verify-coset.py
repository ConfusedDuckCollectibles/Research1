"""Verify every high-score record and confirm exhaustive branch totals."""
import sys,collections
p=101
F=[35,1,0,1]
squares={y*y%p for y in range(1,p)}
def P(z):
    z=[v%p for v in z]
    while z and not z[-1]: z.pop()
    return z
def plus(x,y,k=1):
    a=list(x)+[0]*max(0,len(y)-len(x))
    for j,z in enumerate(y):a[j]+=k*z
    return P(a)
def times(x,y):
    if not x or not y:return []
    a=[0]*(len(x)+len(y)-1)
    for i,u in enumerate(x):
        for j,v in enumerate(y):a[i+j]+=u*v
    return P(a)
def divmodp(x,y):
    assert y
    q=[0]*max(0,len(x)-len(y)+1)
    while len(x)>=len(y):
        j=len(x)-len(y); z=x[-1]*pow(y[-1],-1,p)%p
        q[j]=z; x=plus(x,[0]*j+y,-z)
    return P(q),x
def gcd(x,y):
    while y:x,y=y,divmodp(x,y)[1]
    return P(z*pow(x[-1],-1,p) for z in x) if x else []
def sf(x):
    return len(gcd(x,P(i*x[i] for i in range(1,len(x)))))==1
def val(q,x):
    h=0
    for v in q[::-1]:h=(h*x+v)%p
    return h
def chi(y):
    return 0 if y%p==0 else 1 if y%p in squares else -1
def good(A,B):
    # The effective branch section is reduced on E, not necessarily on P1.
    if not B:return len(A)==4 and sf(A) and gcd(A,F)==[1]
    N=plus(times(A,A),times(F,times(B,B)),-1)
    if not N or (len(A)<4 and len(B)<2):return False
    G=gcd(A,B); q,r=divmodp(N,times(G,G));assert not r
    return sf(q) and gcd(q,G)==[1] and gcd(G,F)==[1]
from pathlib import Path
for l in open(sys.argv[1]):
 t,a,b,N,u,v=map(int,l.split())
 f=[(u**3+a*u+b)%p,(3*u*u+a)%p,3*u%p,1]
 assert v*v%p==f[0] and v
 d=f[1]*pow(2*v,-1,p)%p
 w=(3*u-d*d)*pow(2*v,-1,p)%p
 w3=(1-2*d*w)*pow(2*v,-1,p)%p
 data=[((x-u)%p,y) for x in range(p) if x!=u for y in range(p) if (y*y-x**3-a*x-b)%p==0]
 assert len(data)==N-3
 pth=Path(sys.argv[2])/f"{a}-{b}.txt"
 done={};seen=set();hist=collections.Counter();good_hist=collections.Counter();found=[];hi=collections.Counter()
 for l in pth.read_text().splitlines():
  z=l.split()
  if z[0]=="BASE":assert (a,b,u,v)==tuple(map(int,z[1:]));continue
  if z[0]=="DONE":
   i,g,k=map(int,z[1:]);assert i not in done;done[i]=(g,k);continue
  assert z[0]=="HIT"
  b2,b1,b0,c2,c1,c0,T=map(int,z[1:])
  k=b1 if b2 else 101 if b1 else 102
  assert (b2,b1,b0,c2,c1,c0) not in seen
  seen.add((b2,b1,b0,c2,c1,c0));hi[k]+=1
  B=P([b0,b1,b2]);A=P([b0*v,b0*d+b1*v,c0,c1,c2])
  hp0=2*b0*v;hp1=2*(b0*d+b1*v)
  hm0=c0-b0*w-b1*d-b2*v;hm1=c1-b0*w3-b1*w-b2*d
  S=chi(c2)+chi(hp0)+chi(hm0)+sum(chi(val(A,x)+val(B,x)*y) for x,y in data)
  assert S==T and abs(T)>=50
  hist[abs(T)]+=1
  if (hp0%p or hp1%p) and (hm0%p or hm1%p):
   norm=plus(times(A,A),times(f,times(B,B)),-1)
   if not norm:continue
   G=gcd(A,B)
   # The origin t=0 is handled by the separate local constraints above.
   while G and G[0]==0:G=G[1:]
   while norm and norm[0]==0:norm=norm[1:]
   q,r=divmodp(norm,times(G,G));assert not r
   if sf(G) and sf(q) and gcd(q,G)==[1] and gcd(G,f)==[1]:
    good_hist[N+abs(T)]+=1
    if N+abs(T)>=177:found.append((u,v,A,B,T))
 assert len(done)==103
 for k,(n,h) in done.items():
  assert h==hi[k]
  assert n==(p**3 if k<101 else (p-1)*p**2 if k==101 else (p-1)*p)
 print(t,a,b,u,v,sorted(good_hist.items()),found,flush=True)
