import contextlib,io,ast,re,sys
from collections import Counter,defaultdict
from itertools import product
with contextlib.redirect_stdout(io.StringIO()):
 from oddob import solve_general
 buf=io.StringIO()
 with contextlib.redirect_stdout(buf): nc=solve_general((2,2,1,0),True)
from ellmiller import *
targets={}
tc=Counter()
for l in buf.getvalue().splitlines():
 rr0=int(l.split()[1])
 a,b,c,d=[ast.literal_eval('('+t+')') for t in re.findall(r'\(([^()]*)\)',l)]
 if c[1:2]==(-16,) and d[1:2]==(36,):continue
 w,p1,_=c;w2,p2,_=d
 if w2!=w*w-50:raise ValueError((w,w2))
 n1=32-w-2*p1;n2=690-w*w-2*p2
 key=((-1 if rr0==0 else 1),w)
 targets.setdefault(key,{}).setdefault(n1,set()).add(n2)
 tc[key,n1,n2]+=1
print(nc,sorted(tc.items()),flush=True)
preps=[over(F,add,mul,iv,neg,rr),over(K,A,M,I,N,roots)]
def shapes(key):
 sig,w=key
 for a in (1,ns):
  for b,c,d in product(F,F,[z for z in F if chi[z]==sig]):
   f=d,c,b,a
   if sum(ev(f,x)==0 for x in F)!=3:continue
   if sum(chi[ev(f,x)] for x in F)!=6:continue
   if sum(chi[mul[x][ev(f,x)]] for x in F)+chi[a]!=-w:continue
   if any((mul[d][powr(iv[h],3)],mul[c][powr(iv[h],2)],mul[b][iv[h]],a)<f for h in sq if h):continue
   yield f
for key,tg in sorted(targets.items()):
 sig,w=key;hist=Counter(); nh=Counter(); survivors=[]; nmodels=0
 for f in shapes(key):
  nmodels+=1
  phi,ln,val,proj=preps[0](f)
  pts=curve_points(f)
  pairs=[(x,y) for x,y in pts if (x is None and y<neg[y]) or (x is not None and x<neg[x])]
  S=[(x,y) for x in F for y in rr[phi(x)]]
  assert len(S)+1==26-w and len(pts)==32-w
  triple={}
  for s in S:
   t,l=ln(s,s)
   if t is None:u,k=s,None
   else:u,k=ln(t,s)
   triple.setdefault(u,[]).append((l,) if k is None else (l,k))
  for qy in pairs:
   q,y=qy
   p,*_=proj(qy, q if q is None else neg[q], neg[y] if q is None else y)
   for lines in triple.get(p,[]):
    vals=val(qy,lines,pts)
    for c in tw:
     n1=2+3*sum(mul[c][v] in cube for v in vals if v is not None)
     nh[n1]+=1
     if n1 not in tg:continue
     ps=curve_points(f,K,M,A,roots)
     vs=preps[1](f)[2](qy,lines,ps)
     n2=2+sum(root_count[M[c][v]] for v in vs if v is not None)
     hist[n1,n2]+=1
     if n2 in tg[n1]:survivors.append((f,qy,c,n1,n2))
 print(key,'models',nmodels,'F25',sorted(nh.items()),'F625',sorted(hist.items()),'survived',survivors,flush=True)
