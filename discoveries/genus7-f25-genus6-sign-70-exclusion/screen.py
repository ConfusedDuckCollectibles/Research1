from itertools import product
from fractions import Fraction
from collections import Counter
from functools import lru_cache
from math import factorial, comb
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

TRUNC=8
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


def main():
 # A, genus-six sign cover, N1(D)=70, total branch (1).
 n,defect=5,16
 residue=(1,-10,29,-25,0,0)
 polys=[(1,-defect)]
 for j in range(2,n+1):
  cap=int(comb(n,j)*Fraction(defect,n)**j)
  factors=tuple(factorial(n-k)//factorial(j-k) for k in range(j+1))
  newer=[]
  for p in polys:
   for e in range(((-1)**j*residue[j])%3,cap+1,3):
    q=(*p,(-1)**j*e)
    if allreal([a*b for a,b in zip(q,factors)]):newer.append(q)
  polys=newer
 print("exact real polynomials",len(polys),file=sys.stderr)
 simple_by_parity={}
 for b in parts(10):simple_by_parity.setdefault(product2(b),[]).append(b)
 E=closed((1,0))
 C=closed((1,-10,29,-25,0,0,0,0))
 total=0
 for g in polys:
  possible=simple_by_parity.get(bits2(numerator(g)),[])
  h=(*g,0)
  D=closed(h)
  good=[(s,(1,)) for s in possible if min(D)>=0 and realize(E,C,D,s,(1,))]
  if good:
   total+=len(good)
   print(h,good)
 print("arithmetic rows",total,file=sys.stderr)
if __name__=="__main__":main()
