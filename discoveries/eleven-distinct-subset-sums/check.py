from harper import run
from itertools import combinations
import sys
n=int(sys.argv[1])
F,H,K,AC,T2,T3=run(n)
N=n-3
P=set()
for p,d,r,l,u in T3.values():P.update([(d+1,p),(p,u)])
def count_solve(m,P,extra=(),fixed=()):
 f=F[m-1]; half=2**(m-1)
 R=sorted({s for p in P for s in p}|{s for p in fixed for s in p}|set(extra))
 B=sorted(set(R)|{2*half-r for r in R})
 D={r:set(range(max(0,r-half),min(half,r//2)+1)) for r in B}
 E={}
 def filt(a,b,fn): E.setdefault((a,b),[]).append(fn)
 for a,b in zip(B,B[1:]):
    filt(a,b,lambda x,y,a=a,b=b:0<=y-x<=b-a)
 for a in R:
    b=2*half-a
    filt(a,b,lambda x,y,a=a:y==half-a+x)
 P=dict(P)
 for a,b in P.items():
    filt(a,b,lambda x,y,a=a,b=b:0<=b-y<=half and f[a-x]<=b-y and max(f[x],a-x)<=y)
    if P.get(a-1)==b:filt(a-1,a,lambda x,y:y==x+1)
 for a,b in fixed:
    filt(a,b,lambda x,y,a=a:y==a-x)
 def prop(D):
    while True:
     old=sum(map(len,D.values()))
     for (a,b),L in E.items():
      fn=lambda x,y:all(j(x,y) for j in L)
      if a==b:
       D[a]={x for x in D[a] if fn(x,x)}
      else:
       D[a]={x for x in D[a] if any(fn(x,y) for y in D[b])}
       D[b]={y for y in D[b] if any(fn(x,y) for x in D[a])}
      if not D[a] or not D[b]:return False
     if sum(map(len,D.values()))==old:return True
 def recurse(D):
    if not prop(D):return
    choices=[(len(v),k) for k,v in D.items() if len(v)>1]
    if not choices:
     yield {k:next(iter(D[k])) for k in R}
     return
    for c in sorted(D[min(choices)[1]]):
     Z=D.copy();Z[min(choices)[1]]={c}
     yield from recurse(Z)
 return list(recurse(D))
def exact_sub(m,P,D):
 f=F[m-1];Q=set()
 for a,b in P:
  x,y=D[a],D[b]
  if f[a-x]==b-y:Q.add((a-x,b-y))
  if f[x]==y:Q.add((x,y))
 return Q
import json
checks={}
observed={8:{113:35,114:35,115:36,119:38,120:38,121:39,122:39},
          7:{38:9,39:9,82:30,83:31},6:{29:8,30:8,31:9}}
assert n==11 and H==526 and len(K)==32
assert [AC[i][1] for i in (675,677)]==[211,212]
assert T3[678][:4]==(192,114,44,10)
assert T3[684][:4]==(193,115,45,10)
assert [T3[i][1]+1 for i in (674,677,709,712,719)]==[114,115,120,121,122]
for m,num in ((8,16),(7,64),(6,8)):
    ds=count_solve(m,P,extra=set(a-1 for a,b in P))
    assert len(ds)==num
    for d in ds:
        assert all(d[r]==c for r,c in observed[m].items())
    Q=set.intersection(*(exact_sub(m,P,d) for d in ds))
    for m0,req in ((8,{(36,79),(39,82)}),(6,{(8,21),(9,22),(21,30),(22,30)})):
        if m==m0: assert req<=Q
    checks[m]={"parent":sorted(P),"child":sorted(Q),"counts":observed[m],"solutions":num}
    P=Q
with open("certificate.json","w") as fp: json.dump(checks,fp,indent=2)
assert 525+526-517-524==10
print("At most 526 forces an exact collision. Eleven-term lower bound: 527.")
