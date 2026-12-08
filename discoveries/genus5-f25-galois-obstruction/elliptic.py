from itertools import product
import os
from collections import Counter
q=25; O=None
M=range(q)
def add0(a,b):return (a%5+b%5)%5+5*((a//5+b//5)%5)
def mul0(a,b):
 a0,a1,b0,b1=a%5,a//5,b%5,b//5
 if os.environ.get("ALT_FIELD")=="1":
  return (a0*b0+4*a1*b1)%5+5*((a0*b1+a1*b0+4*a1*b1)%5)
 return (a0*b0+2*a1*b1)%5+5*((a0*b1+a1*b0)%5)
plus=[[add0(a,b) for b in M] for a in M]
mul=[[mul0(a,b) for b in M] for a in M]
neg=[mul[4][a] for a in M]
inv=[0]+[mul[a].index(1) for a in range(1,q)]
def power(a,n):
 z=1
 for _ in range(n):z=mul[z][a]
 return z
squares={mul[y][y] for y in range(1,q)}
chi=[0]+[1 if a in squares else -1 for a in range(1,q)]
def point_add(P,Q,A):
 if P is O:return Q
 if Q is O:return P
 x,y=P;X,Y=Q
 if x==X:
  if plus[y][Y]==0:return O
  slope=mul[plus[mul[3][mul[x][x]]][A]][inv[mul[2][y]]]
 else:slope=mul[plus[Y][neg[y]]][inv[plus[X][neg[x]]]]
 h=plus[plus[mul[slope][slope]][neg[x]]][neg[X]]
 return h,plus[mul[slope][plus[x][neg[h]]]][neg[y]]
def negate(R):return O if R is O else (R[0],neg[R[1]])
def fchar(P,R,a,A):
 Q=point_add(P,negate(R),A)
 return 1 if Q is O else chi[plus[Q[0]][neg[a]]]
def equal_nonsplit(A,R,a,b):
 if R is O:return a==b
 r,y=R
 if y:return False
 assert a!=r # a nonsplit fiber has no rational point
 return b==plus[r][mul[plus[mul[3][mul[r][r]]][A]][inv[plus[a][neg[r]]]]]
if __name__=='__main__':
 seen=set()
 count=Counter();hi=Counter()
 for A,B in product(M,repeat=2):
  if (A,B) in seen:continue
  for u in range(1,q):seen.add((mul[power(u,4)][A],mul[power(u,6)][B]))
  disc=plus[mul[4][power(A,3)]][mul[2][power(B,2)]]
  if not disc:continue
  ys=[plus[plus[power(x,3)][mul[A][x]]][B] for x in M]
  Ps=[O]+[(x,y) for x in M for y in M if mul[y][y]==ys[x]]
  n=len(Ps)
  if n not in (32,36):continue
  valid=[a for a in M if ys[a]]
  zero=[tuple(fchar(P,O,a,A) for P in Ps) for a in valid]
  wanted=(10,) if n==32 else (6,10)
  good=[(a,v) for a,v in zip(valid,zero) if abs(sum(v)) in wanted]
  count[(n,'classes')]+=1
  for R in Ps:
   for b in valid:
    v=tuple(fchar(P,R,b,A) for P in Ps)
    sv=sum(v)
    if abs(sv) not in wanted:continue
    for a,u in good:
     su=sum(u)
     if n==36 and abs(su)==abs(sv)==6:continue
     if any(x==y==0 for x,y in zip(u,v)):continue
     if 0 not in u and 0 not in v and equal_nonsplit(A,R,a,b):continue
     count[(n,'matched')]+=1
     # Fixed signs making each genus-two factor a candidate; the product
     # sign is constrained. Point counts of a branched quadratic cover
     # above each rational base point: 1 plus its local square character.
     w=sum(x*y for x,y in zip(u,v))*(1 if su*sv>0 else -1)
     total=n+abs(su)+abs(sv)+w
     hi[n]=max(hi[n],total)
     if total>=72:print('HIT',n,A,B,R,a,b,abs(su),abs(sv),w,total)
 print(count)
 print(hi)
