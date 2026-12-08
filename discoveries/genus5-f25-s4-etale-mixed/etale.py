from itertools import permutations,product
Id=tuple(range(4))
G=set(permutations(Id))
def mul(a,b): return tuple(a[x] for x in b)
def inv(g): return tuple(g.index(x) for x in Id)
def cyc(g):
 seen=set(); ls=[]
 for i in Id:
  if i in seen:continue
  j=i;r=0
  while j not in seen:
   seen.add(j);r+=1;j=g[j]
  ls.append(r)
 return tuple(sorted(ls))
types=[(1,1,1,1),(1,1,2),(2,2),(1,3),(4,)]
reps=[min(g for g in G if cyc(g)==t) for t in types]
V={g for g in G if cyc(g) in [types[0],types[2]]}
A={g for g in G if (4-len(cyc(g)))%2==0}
S={g for g in G if g[3]==3}
B=S&A
D={g for g in G if mul(mul(g,reps[2]),inv(g))==reps[2]}
def burn(H,I,f):
 # Average the fixed points of i*f on G/H; each stable I-orbit contributes one.
 return sum(sum(mul(mul(inv(g),mul(i,f)),g) in H for g in G)
            for i in I)//(len(H)*len(I))

def orbits(H,I,f):
 cs={frozenset(mul(g,h) for h in H) for g in G}
 def act(g,c): return frozenset(mul(g,j) for j in c)
 oo={frozenset(act(i,c) for i in I) for c in cs}
 return sum(frozenset(act(f,c) for c in o)==o for o in oo)
Hs=[S,A,D,B,{Id}]
def vals(p,f):
 I={Id}; x=p
 while x!=Id: I.add(x);x=mul(x,p)
 bn=tuple(burn(H,I,f) for H in Hs)
 ors=tuple(orbits(H,I,f) for H in Hs)
 assert bn==ors,(I,f,bn,ors)
 return bn
opts={}
for j in [1,2,3,4]:
 p=reps[j];I={Id};x=p
 while x!=Id:I.add(x);x=mul(x,p)
 opts[j]=sorted(set((vals(p,f),vals(p,mul(f,f))) for f in G if {mul(mul(f,x),inv(f)) for x in I}==I))
print('branch options (C,W,R,D,Z) over k, k2',opts,flush=True)
def rr(k,t1,t2):
 if k==0:return t1==t2==0
 if k==1:return abs(t1)<=10 and t2==t1*t1-50
 if k==2:
  disc=2*(t2+100)-t1*t1
  return abs(t1)<=20 and 0<=disc<=(20-abs(t1))**2 and (t2-t1)%2==0
 return abs(t1)<=10*k and abs(t2)<=50*k and (t2-t1)%2==0 and k*(t2+50*k)>=t1*t1
def torsion(k,t1,t2):
 if (t1-2*k)%4:return False
 if k>=2 and ((t1-2*k)**2-(t2+54*k-4*t1))%32:return False
 return True
def poss(n,j):
 # list possible ramified-place contribution pairs to F25, F625, also branch base counts
 out=set()
 for r in range(n+1):
  for s in range((n-r)//2+1):
   if n-r-2*s in (1,2):continue
   for m in product(opts[j],repeat=r+s):
    q=tuple(sum(a[k] for a,b in m[:r]) for k in range(5))
    q2=tuple(sum(b[k] for a,b in m[:r])+2*sum(a[k] for a,b in m[r:]) for k in range(5))
    out.add((r,r+2*s,q,q2))
 return out
def solve_general(ns,details=False):
 d,e,f,g=ns
 gw=(d+g)//2
 gr=gw+f
 gt=4+(d-g)//2
 pools=[poss(n,j) for j,n in enumerate(ns,1)]
 if f>=1:
  saved=opts[3]
  opts[3]=[(a,b) for a,b in saved if a[1]==2]
  pools[2]=poss(f,3)
  opts[3]=saved # Cubic branch weights 1 and 2 must be rational.
 branches=set()
 for prof in product(*pools):
  branches.add((prof[0][0],prof[2][0],sum(x[0] for x in prof),sum(x[1] for x in prof),
                tuple(sum(x[2][i] for x in prof) for i in range(5)),
                tuple(sum(x[3][i] for x in prof) for i in range(5))))
 cnt=0
 bounds={}
 for odd,rt,rb1,rb2,h1,h2 in branches:
  n1=32-rb1; n2=640-rb2
  c1=72-h1[0]; c2=440-h2[0]
  for even1 in range(n1+1):
   W1=h1[1]+2*even1
   ws=32-W1
   if W1<0 or abs(ws)>10*gw:continue
   eeven=[]
   for even2 in range(max(0,(640-50*gw-h2[1]+1)//2),min(n2,(640+50*gw-h2[1])//2)+1):
    W2=h2[1]+2*even2
    if W2<W1 or (W2-W1)%2 or not rr(gw,ws,640-W2):continue
    eeven.append((even2,W2))
   if not eeven:continue
   for l1 in range(even1+1):
    t31=even1-l1
    p1=32-(3*l1+n1-even1+h1[2])
    if abs(p1)>10*gr or ((e+g)>0 and (p1-2*gr)%4):continue
    for a1 in range(l1+1):
     cd1=l1-a1
     t1,rem=divmod(c1-4*a1-t31,2)
     if rem or not 0<=t1<=n1-even1:continue
     q4=n1-even1-t1
     q1=W1+40-(8*a1+2*t31+h1[3])
     if abs(q1)>10*gt:continue
     z1=24*a1+h1[4]
     for even2,W2 in eeven:
      # p2=640-(3*L2+n2-even2+h2[2]), with L2=even2-t32.
      rbase=640-3*even2-n2+even2-h2[2]
      lo=max(t31,(-50*gr-rbase+2)//3)
      hi=min(even2-a1-cd1-t1-q4,(50*gr-rbase)//3)
      for t32 in range(lo+((t31-lo)&1),hi+1,2):
       p2=rbase+3*t32
       if not rr(gr,p1,p2) or ((e+g)>0 and not torsion(gr,p1,p2)):continue
       if e+g==0:
        a1t,b1t=divmod(p1-2*gr,2); a2t,b2t=divmod(p2+54*gr-4*p1,4)
        if b1t or b2t or (a1t*a1t-a2t)%2:continue
       l2=even2-t32
       qbase=W2-200-2*t32-h2[3]
       lo2=max(a1+cd1+t1,(qbase-50*gt+7)//8)
       hi2=min(l2-q4,(qbase+50*gt)//8)
       for a2 in range(lo2+((a1+cd1+t1-lo2)&1),hi2+1,2):
        cd2=l2-a2
        if (cd2-q4)%2:continue
        t2,rem=divmod(c2-4*a2-t32,2)
        if rem or t2<0 or t2%2 or t2>n2-even2 or (n2-even2-t2)%2:continue
        q2=qbase-8*a2
        if not rr(gt,q1,q2):continue
        z2=24*a2+h2[4]
        if z2<z1 or (z2-z1)%2:continue
        cnt+=1
        if details: print("profile",odd,rt,rb1,rb2,h1,h2,(ws,p1,q1),(640-W2,p2,q2),z1,z2)
        if d>=4:return len(branches),1,[] # only test feasibility in larger remaining searches
        bd=bounds.setdefault((rb1,rb2),[0]*2)
        bd[0]+=1;bd[1]=max(bd[1],W1)
 return len(branches),cnt,sorted(bounds)
if __name__=='__main__':
 import sys
 if "--details" in sys.argv:
  print(solve_general((0,0,1,2),details=True))
  raise SystemExit
 for ns in product(range(9),range(5),range(5),range(3)):
  d,e,f,g=ns
  if d+2*e+2*f+3*g!=8 or (d+g)%2:continue
  print(ns,solve_general(ns),flush=True)

