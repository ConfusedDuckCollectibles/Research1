import contextlib,sys,io,ast,re
from collections import Counter,defaultdict
from itertools import product,combinations
with contextlib.redirect_stdout(io.StringIO()):
 from profiles import solve_general
from twoell import *
tc=Counter();targets={}
for sig in [(1,0,2,1),(2,1,2,0)]:
 buf=io.StringIO()
 with contextlib.redirect_stdout(buf): nc=solve_general(sig,True)
 for l in buf.getvalue().splitlines():
  _,odd,rt,*_=l.split()
  rf=(-1 if int(odd)==0 else 1) if sig==(2,1,2,0) else 1
  a,b,c,d=[ast.literal_eval('('+t+')') for t in re.findall(r'\(([^()]*)\)',l)]
  w,p1,_=c;w2,p2,_=d
  assert w2==w*w-50
  n1=32-w-2*p1;n2=690-w*w-2*p2
  key=(rf,w,int(rt))
  targets.setdefault(key,{}).setdefault(n1,set()).add(n2)
  tc[sig,key,n1,n2,p1,p2]+=1
 print(sig,nc,flush=True)
print('targets',targets,flush=True)
preps=[over(F,add,mul,iv,neg,rr),over(K,A,M,I,N,roots)]
def shapes(sig,w):
 for a in (1,ns):
  for b,c,d in product(F,F,[z for z in F if chi[z]==sig]):
   f=d,c,b,a
   if sum(ev(f,x)==0 for x in F)!=3:continue
   if sum(chi[ev(f,x)] for x in F)!=6:continue
   if sum(chi[mul[x][ev(f,x)]] for x in F)+chi[a]!=-w:continue
   if any((mul[d][powr(iv[h],3)],mul[c][powr(iv[h],2)],mul[b][iv[h]],a)<f for h in sq if h):continue
   yield f
def fieldpow(x,k):
 z=1
 while k:
  if k&1:z=M[z][x]
  x=M[x][x];k//=2
 return z
Frob=[fieldpow(x,25)for x in K]
def frob(p):
 x,y=p;return (None if x is None else Frob[x],Frob[y])
def tau(p):
 x,y=p;return (None,N[y]) if x is None else (N[x],y)
def tauid(P):
 return min(str(P),str(tau(P)))
surv=[]
for key,tg in sorted(targets.items()):
 sig,w,rt=key; h=Counter();allh=Counter();nmodels=0
 for f in shapes(sig,w):
  nmodels+=1
  phi,ln,_,proj,v0=preps[0](f)
  phi1,ln1,_,proj1,v1=preps[1](f)
  pts=curve_points(f)
  ps=curve_points(f,K,M,A,roots)
  S=[(x,y) for x in F for y in rr[phi(x)]]
  assert len(S)+1==26-w and len(pts)==32-w
  triple={None:[()]}
  for s in S:
   t,l=ln(s,s)
   if t is None:u,k=s,None
   else:u,k=ln(t,s)
   triple.setdefault(u,[]).append((l,) if k is None else (l,k))
  if rt==2:
   raws=[z for z in pts if tau(z)!=z]
   pairs=[(p,q) for p,q in combinations(raws,2) if tau(p)!=q]
  else:
   assert rt==0
   pairs=[(p,frob(p))for p in ps if len({p,frob(p),tau(p),tau(frob(p))})==4 and str(p)==min(map(str,(p,frob(p),tau(p),tau(frob(p)))))]
  def above(z):return proj1(z,*tau(z))[0]
  for br in pairs:
   P,Q=map(above,br)
   assert P is not None and Q is not None
   u,k=ln1(P,Q)
   assert all(x=='vert' or x<25 for x in k)
   for L in triple.get(u,[]):
    va=v1(br,L,k,pts,4 if rt else 0)
    assert all(x is None or x<25 for x in va)
    for c in tw:
     p=4 if rt else 0
     n1=p+3*sum(mul[c][x] in cube for x in va if x is not None)
     allh[n1]+=1
     if n1 not in tg:continue
     vb=v1(br,L,k,ps,4)
     n2=4+sum(root_count[M[c][x]] for x in vb if x is not None)
     h[n1,n2]+=1
     if n2 in tg[n1]:surv.append((key,f,br,c,L,k,n1,n2));print('SURV',surv[-1],flush=True)
 print(key,'models',nmodels,'hist0',sorted(allh.items()),'hist1',sorted(h.items()),flush=True)
print('total',len(surv),flush=True)
