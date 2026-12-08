from ell import *
from itertools import combinations
import numpy as np
from ast import literal_eval
from collections import Counter,defaultdict
data=defaultdict(set)
for l in open('profiles.txt'):
 if not l.startswith('profile '):continue
 tags=l.split()[:5]
 if 'profile'!=tags[0]:continue
 rt,rb2=int(tags[2]),int(tags[4])
 import re
 z=re.findall(r'\(([^()]*)\)',l)
 p1=literal_eval('('+z[2]+')')[1]
 p2=literal_eval('('+z[3]+')')[1]
 data[(rt,rb2)].add((32-2*p1,640-2*p2))
def cls(tab,gn,q):
 z=[0,len(tab)-1]
 p=lambda n:powerM(n,(q-1)//3)
 t=[1,p(gn),p(M[gn][gn])]
 assert len(set(t))==3
 return [3 if not x else t.index(p(x)) for x in range(q)]
cl25=[3 if not a else [1,powr(gn,8),powr(mul[gn][gn],8)].index(powr(a,8)) for a in F]
cl625=cls(M,gn,625)
cnt=Counter()
def orbits(p,w,tr):
 ix={P:i for i,P in enumerate(w)}
 r=[U for U in p if ix[U]<ix[tr[U]]]
 q=[]
 for U in w:
  V=frob(U)
  s={U,V,tr[U],tr[V]}
  if len(s)==4 and ix[U]==min(ix[X] for X in s):q.append(U)
 return r,q
def arr(pair,pts,ev,cl):
 l,h,bs=pair
 return np.array([3 if P in bs else cl[ev(l,h,P)] for P in pts],dtype=np.int8)
def count(x,y,c):
 b=(x==3)|(y==3)
 return int(np.count_nonzero(b)+3*np.count_nonzero(~b&((x+y+c)%3==0)))
for eq,p in curves():
 w=points(eq,K,A,M,roots)
 assert len(w)==640
 for T in [U for U in p if U[1]==0]:
  a,ev,co=ell(eq,A,M,I,N)
  tr={U:a(U,T) for U in w};assert all(tr[tr[U]]==U and tr[U]!=U for U in w)
  r,q=orbits(p,w,tr)
  print('model',eq,T,len(r),len(q),flush=True)
  pix={P:i for i,P in enumerate(p)}
  ptau=np.array([pix[tr[P]] for P in p])
  def pre(P,Q):
   c=co(P,Q,T)
   assert all(x is None or x<25 for x in (*c[0][1:],*c[1][1:]))
   v=arr(c,p,ev,cl25); wv=arr(c,w,ev,cl625)
   z=(v!=3)&(v[ptau]!=3)
   cls=(v[z]+v[ptau[z]])%3
   assert len(set(cls))==1
   return int(cls[0]),v,wv
  rr={(i,j,d,e):pre(tr[r[i]] if d else r[i],tr[r[j]] if e else r[j])
      for i,j in combinations(range(len(r)),2) for d,e in product(range(2),repeat=2)}
  qq={(i,d):pre(P,frob(P)) for i,U in enumerate(q) for d,P in enumerate((U,tr[U]))}
  def match(k,t,u,b):
   c=(t[0]+u[0])%3
   n1=count(t[1],u[1],c)
   cnt[k,'N1']+=1
   if n1 not in n1s[k]:return
   cnt[k,'N2']+=1
   n2=count(t[2],u[2],c)
   if (n1,n2) in data[k]:
    print('SURV',k,eq,T,b,tw[c],n1,n2,flush=True)
    cnt[k,'PASS']+=1
  n1s={k:{a for a,b in z} for k,z in data.items()}
  for i,j,l,m in ([] if "mixed" in sys.argv else combinations(range(len(r)),4)):
   for b,c,d in product(range(2),repeat=3):
    match((4,4),rr[i,j,0,b],rr[l,m,c,d],tuple(tr[r[x]] if u else r[x] for x,u in zip((i,j,l,m),(0,b,c,d))))
  for i,j in combinations(range(len(r)),2):
   for l in range(len(q)):
    for b,d in product(range(2),repeat=2):
     P=tr[q[l]] if d else q[l]
     match((2,4),rr[i,j,0,b],qq[l,d],(r[i],tr[r[j]] if b else r[j],P,frob(P)))
  for i,j in ([] if "mixed" in sys.argv else combinations(range(len(q)),2)):
   for b in range(2):
    Q=tr[q[j]] if b else q[j]
    match((0,4),qq[i,0],qq[j,b],(q[i],frob(q[i]),Q,frob(Q)))
print('totals',sorted(cnt.items()),flush=True)
