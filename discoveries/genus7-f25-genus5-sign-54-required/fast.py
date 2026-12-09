from itertools import product
from fractions import Fraction
from collections import Counter
from functools import lru_cache
from math import factorial, comb
from sympy import Symbol, Poly, expand, cancel
from math import gcd
from functools import reduce

def trim(a):
 i=0
 while i<len(a) and a[i]==0:i+=1
 return a[i:]
def prem(a,b):
 s=abs(b[0]);sg=1 if b[0]>0 else -1
 while len(a)>=len(b):
  k=a[0]*sg
  a=trim([v*s-(k*b[i] if i<len(b) else 0) for i,v in enumerate(a)])
  if a:
   g=reduce(gcd,a)
   if g>1:a=[v//g for v in a]
 return a
def val(a,x):
 v=0
 for k in a:v=v*x+k
 return v
def variation(signs):
 s=[z>0 for z in signs if z]
 return sum(x!=y for x,y in zip(s,s[1:]))
def allreal(a):
 a=a[:]
 while len(a)>1 and not a[-1]:a.pop()
 while len(a)>1 and val(a,20)==0:
  d=[a[0]]
  for v in a[1:-1]:d.append(d[-1]*20+v)
  assert d[-1]*20+a[-1]==0
  a=d
 if len(a)<2:return True
 seq=[a,[v*(len(a)-1-i) for i,v in enumerate(a[:-1])]]
 while len(seq[-1])>1:
  z=prem(*seq[-2:])
  if not z:break
  seq.append([-v for v in z])
 return variation([q[-1] for q in seq])-variation([val(q,20) for q in seq])==len(a)-len(seq[-1])

import sys

x,t=Symbol('x'),Symbol('t')
TRUNC=8
def pol(seq):return Poly.from_list(seq,x)
@lru_cache(None)
def base(n):
 if not n:return (1,)
 c=[0]*(2*n+1)
 for i,a in enumerate(base(n-1)):
  for j,b in enumerate((1,10,25)):c[i+j]+=a*b
 return tuple(c)
def numerator(seq):
 n=len(seq)-1
 c=[0]*(2*n+1)
 for i,a in enumerate(seq):
  for j,b in enumerate(base(n-i)):c[i+j]+=int(a)*b
 return c

def closed(seq):
 w=numerator(seq)
 coeff=w
 s=[0]; pt=[0]
 for k in range(1,TRUNC+1):
  sk=-(k*coeff[k] if k<len(coeff) else 0)-sum(coeff[i]*s[k-i] for i in range(1,min(k,len(coeff))))
  s.append(sk)
  z=25**k+1-sk-sum(i*pt[i] for i in range(1,k) if k%i==0)
  assert z%k==0
  pt.append(int(z//k))
 return tuple(pt)

def parts(n,small=1):
 if n==0:
  yield ()
 for i in range(small,n+1):
  for w in parts(n-i,i):yield (i,*w)

def product2(degrees):
 f=1
 for d in degrees: f^=f<<d # polynomial bits
 return f

def bits2(p):
 return sum((c%2)<<i for i,c in enumerate(p))

def realize(B,C,D,ss,tt):
 # Low degrees must realize the same Frobenius orbit counts on both covers.
 sa=Counter(ss); ta=Counter(tt)
 C=list(C);D=list(D)
 for d in range(1,TRUNC+1):
  r,s=sa[d],ta[d]
  temp=D[d]-r-2*s
  if temp<0 or temp%2:return False
  U=B[d]-r-s
  tr=U-temp//2
  temp=C[d]-tr-2*r-s
  if temp<0 or temp%3:return False
  sp=temp//3
  cy=U-tr-sp
  if min(tr,sp,cy)<0:return False
  if d*2<=TRUNC:
    C[2*d]-=tr
    D[2*d]-=tr
  if d*3<=TRUNC:C[3*d]-=cy
 return True

def find(b,kind):
 n=(7-b)-1
 divE=(1,0) if kind=='A' else (1,-1) # sign cover contains the same elliptic factor
 Cpol=(1,0,0,0,0,0,0,0)
 if kind=='A':
  Cpol=(1,-10,29,-25,0,0,0,0)
  residue=(1,-10,29,-25)+(0,)*(n-3)
  uplim=76-int(sys.argv[4]) if len(sys.argv)>4 else 76-57
  patterns={0:[()],1:[(1,)],2:[(1,1)],3:[(1,1,1),(3,)]}[b]
 else:
  Cpol=tuple(pol((1,-4)).mul(pol((1,-1))**6).all_coeffs())
  # P_D mod3 is (1+t^2)^6 times either (1-t)^2/no factor,
  # hence shifted polynomial x(x-1)^6 / (x-1)^6, divide by x-4 ≡ x-1.
  residue=tuple(pol((1,0) if b==0 else (1,)) .mul(pol((1,-1))**5).all_coeffs())
  uplim=26+10*(n+1)-54-2*b
  patterns={0:[()],1:[(1,)]}[b]
 assert len(residue)==n+1
 simple_by_parity={}
 for branch in parts(12-2*b):
  simple_by_parity.setdefault(product2(branch),[]).append(branch)
 C=closed(Cpol);E=closed(divE)
 counts=Counter()
 sols={}
 for defect in range((-int(residue[1]))%3,uplim+1,3):
  # x−4 contributes defect 4 in the ordinary case.
  if kind=='B' and 26+10*(n+1)-defect-4 <54+2*b: continue
  seq=[(1,-defect)]
  for j in range(2,n+1):
   bound=int(comb(n,j)*Fraction(defect,n)**j)
   fac=tuple(factorial(n-k)//factorial(j-k) for k in range(j+1))
   new=[]
   for a in seq:
    for e in range(((-1)**j*int(residue[j]))%3,bound+1,3):
     v=(*a,(-1)**j*e)
     f=[c*k for c,k in zip(v,fac)]
     real=allreal(f)
     if len(sys.argv)>3 and sys.argv[3]=="sympy":
      real=sum(e*h.count_roots(0,20) for h,e in pol(f).sqf_list()[1])==len(f)-1
     if real:new.append(v)
   seq=new
  counts["Weil residues"]+=len(seq)
  print("defect",defect,"real polynomials",len(seq),file=sys.stderr)
  for p in seq:
   BP=numerator(p)
   possible=simple_by_parity.get(bits2(BP))
   if not possible:continue
   counts["branch parity"]+=1
   Dp=(*p,0) if kind=="A" else tuple(pol(p).mul(pol(divE)).all_coeffs())
   D=closed(Dp)
   if min(D)<0:continue
   counts["nonnegative places"]+=1
   good=[(s,t) for s,t in product(possible,patterns) if realize(E,C,D,s,t)]
   if not good:continue
   counts["S3 orbit counts"]+=1
   sols[Dp]=good
 print("case",kind,b,dict(counts),"number of pattern rows",sum(map(len,sols.values())))
 for row, good in sols.items(): print(row,good)
 return sols

if __name__=='__main__':
 find(int(sys.argv[2]),sys.argv[1])
