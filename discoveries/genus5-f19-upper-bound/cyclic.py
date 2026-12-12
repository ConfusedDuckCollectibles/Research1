"""Independent cyclic cubic test via interpolation, not Miller functions."""
import sys
from collections import Counter
F=19; q=361; d=int(sys.argv[1]) if len(sys.argv)>1 else 3
def sub(a,b):return ((a%19-b%19)%19)+19*((a//19-b//19)%19)
def add(a,b):return ((a%19+b%19)%19)+19*((a//19+b//19)%19)
def mul(a,b):
 x,y=a%19,a//19;u,v=b%19,b//19
 return ((x*u+d*y*v)%19)+19*((x*v+y*u)%19)
def conj(a):return a%19+19*(-(a//19)%19)
def inv(z):
 assert z
 p=conj(z); return mul(p,pow(mul(z,p),-1,19))
def fsolve(mat):
 a=[list(x) for x in mat];j=0;found=[]
 for k in range(6):
  i=next((i for i in range(j,6) if a[i][k]),None)
  if i is None:continue
  a[j],a[i]=a[i],a[j]
  t=pow(a[j][k],-1,19)
  a[j]=[(t*x)%19 for x in a[j]]
  for l in range(6):
   if l!=j and a[l][k]:
    t=a[l][k];a[l]=[(x-t*y)%19 for x,y in zip(a[l],a[j])]
  found.append(k);j+=1
 if j==6:return None
 assert j==5
 z=[0]*6;i=next(i for i in range(6) if i not in found)
 z[i]=1
 for n,k in enumerate(found):z[k]=-a[n][i]%19
 return tuple(z)
def rr(L):return tuple(v%19 for v in L),tuple(v//19 for v in L)
SQ=[[] for _ in range(q)]
for y in range(q):SQ[mul(y,y)].append(y)
classes=[{pow(x,3,19) for x in range(1,19)}]
classes=[{(u*v)%19 for v in classes[0]} for u in [1,2,4]]
assert sum(map(len,classes))==len(set.union(*classes))==18
for a,b in [(1,14),(2,11)]:
 fin=[];places=[]
 for x in range(q):
  x2,x3=mul(x,x),mul(mul(x,x),x)
  for y in SQ[add(add(x3,mul(a,x)),b)]:
   if (x,y)>(conj(x),conj(y)):continue
   cc=(1,x,y,x2,mul(x,y),x3)
   if x<19 and y<19:fin.append(cc);continue
   assert y
   yy=mul(add(mul(3,x2),a),inv(mul(2,y)))
   dc=(0,1,yy,mul(2,x),add(mul(x,yy),y),mul(3,x2))
   places.append(rr(cc)+rr(dc))
 N=Counter();seen=set()
 for i,p in enumerate(places):
  for j,q_ in enumerate(places):
   if i==j:continue
   c=fsolve(p[:2]+q_)
   if c is None:continue
   assert c[-1]!=0
   v=pow(c[-1],-1,19); c=tuple(x*v%19 for x in c)
   assert c not in seen;seen.add(c)
   vals=[sum(a*b for a,b in zip(c,col))%19 for col in fin]+[1]
   assert min(vals)>0 and len(vals)==25
   good=max(sum(x in cl for x in vals) for cl in classes)
   N[good]+=1
 print(a,b,len(places),len(seen),sorted(N.items()),max(N))
