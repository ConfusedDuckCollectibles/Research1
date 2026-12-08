from bitangent import *
from itertools import combinations
L=[l for l,_ in hit]
ref=L.pop(0)
def ops(S,Ar,Mr,Inv,Neg):
 def pl(*v):
  r=0
  for x in v:r=Ar[r][x]
  return r
 def pr(*v):
  r=1
  for x in v:r=Mr[r][x]
  return r
 def pw(x,n):
  a=1
  while n:
   if n&1:a=pr(a,x)
   x=pr(x,x);n//=2
  return a
 def cv(a,b):
  c=[0]*5
  for i,x in enumerate(a):
   for j,y in enumerate(b[:5-i]):c[i+j]=pl(c[i+j],pr(x,y))
  return c
 def form(P):
  a=[0]*5
  for z,i,j,k in mons:
   v=[z]+[0]*4
   for V,n in zip(P,[i,j,k]):
    for _ in range(n):v=cv(v,V)
   a=[pl(r,s)for r,s in zip(a,v)]
  return a
 def lead(P, custom=None):
  c=next(i for i,x in enumerate(P)if x)
  P=[pr(x,Inv[P[c]])for x in P]
  p=[ [x,0,0,0,0]for x in P]
  assert not form(p)[0]
  a,b=[j for j in range(3)if j!=c]
  p[b][1]=1
  slope=form(p)[1]
  if not slope:
   p[b][1]=0
   a,b=b,a
   p[b][1]=1
   slope=form(p)[1]
  assert slope
  p[b][1]=0
  p[a][1]=1
  for i in range(1,5):p[b][i]=pr(Neg[form(p)[i]],Inv[slope])
  res=0
  def local(l):
   hh=[pl(*(pr(s[j],l[j])for j in range(3)))for s in zip(*p)]
   i=next(i for i,x in enumerate(hh)if x)
   assert i%2==0
   return hh[i]
  if custom is not None:return local(custom)
  d=local(ref)
  for i,l in enumerate(L):
   ca=pw(pr(local(l),d),(len(S)-1)//2)
   assert ca in (1,4)
   res|=(ca==4)<<i
  return res
 def coords(x,t):
  t2=pr(t,t)
  return (Neg[pl(pr(x,pl(t2,1)),1)], Neg[pr(t,pl(pr(x,pl(t2,1)),1))], pl(Neg[pr(x,pl(pr(t2,t2),1))],pr(2,t2),3))
 return lead,coords,pl,pr,pw
L1,c1,pl,pr,pw=ops(F,add,mul,iv,neg)
L2,c2,a2,m2,p2=ops(K,A,M,I,N)
rootsT={};box=[];tp=Counter()
for x in F:
 if not x:continue
 for y in rr[pl(pr(x,x,x),pr(4,x),1)]:
  ts=[t for t in K if a2(t,m2(x,a2(m2(2,t,t,t),t)))==y]
  if len(ts)==0:tp[0]+=1;continue
  if len(ts)==1:tp[3]+=1;continue # irreducible cubic, no root in degree-two field
  assert len(ts)==3
  rat=[t for t in ts if t<25]
  for t in rat:
   a,b=[v for v in ts if v!=t]
   if a<25:mask=L1(c1(x,a))^L1(c1(x,b)); n=2
   else:
    assert b==p2(a,25)
    mask=L2(c2(x,a));n=0
   box.append(((x,y),t,n,mask,[(1,c1(x,v)) for v in (a,b)] if n else [(2,c2(x,a))]))
  tp[len(rat)]+=1
print('fibres',tp,'branch components',len(box),'distinct parity',len(set(r[3] for r in box)))
sur=[(p,q) for p,q in combinations(box,2)if p[0]!=q[0] and p[3]==q[3]]
print('pairs',len(sur),Counter(p[2]+q[2]for p,q in sur))
