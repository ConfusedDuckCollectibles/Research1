from math import comb
from functools import cache
from bisect import bisect_right
from itertools import accumulate
def C(n,r):return comb(n,r) if 0<=r<=n else 0
@cache
def A(n):return [0]+list(accumulate(C(n,r) for r in range(n+1)))
@cache
def U(n,r,u):
 if not u or r==n:return 0
 if not r:return n
 if u==C(n,r):return C(n,r+1)
 a=C(n-1,r-1)
 return U(n-1,r-1,u) if u<=a else C(n-1,r)+U(n-1,r,u-a)
@cache
def F(n,s):
 assert 0<=s<=2**n
 if s in (0,2**n):return s
 r=bisect_right(A(n),s)-1
 u=s-A(n)[r]
 return A(n)[r+1]+U(n,r,u)
@cache
def H(n):return sum(C(j,j//2) for j in range(n))
O=[0,1,3,4,10,11,13,14,35,36,38,39,45,46,48,49]
@cache
def K0(n):
 if n==10:return 288
 assert n>10
 q=K0(n-1)
 r=bisect_right(A(n-1),q)-1
 if n%2: return A(n)[r+1]+q-A(n-1)[r]
 return A(n)[r]+q-A(n-1)[r]+C(n-1,r-1)
def pred(lo,hi,P):
 # greatest passing monotone predicate, or lo-1
 s=lo-1;t=hi+1
 while t-s>1:
  m=(s+t)//2
  if P(m):s=m
  else:t=m
 return s
@cache
def critical(n):
 if n==6:return [i for i in range(1,2**n) if F(n,i)==i+H(n)]
 out=set()
 for k in critical(n-1):
  for r in [bisect_right(A(n-1),k)-1,bisect_right(A(n-1),k)-2]:
   if not 0<=r<=n-1:continue
   u=k-A(n-1)[r]
   if not 0<=u<=C(n-1,r):continue
   if C(n-1,r+1)==H(n)-H(n-1):out.add(A(n)[r+1]+u)
   if C(n-1,r)==H(n)-H(n-1):out.add(A(n)[r]+C(n-1,r-1)+u)
 return sorted(out)
def top(n,K=None):
 h=H(n);k=K0(n); K=[k+o for o in O] if K is None else K;T=[]
 for i,k in enumerate(K):
  assert F(n,k)==k+h
  cmax=pred(0,k//2,lambda c:F(n-1,c)+c<=k)
  cmin= -pred(-(k//2),-max(0,k-2**(n-1)),lambda c:F(n-1,k+c)+c<=h)
  assert cmin==cmax,(n,k,cmin,cmax)
  c=cmax;a=k-c;e=i%2
  # s1=s2+e, s0=a-s1 s3=c-s2
  h2=2**(n-2); low=max(0,a-e-h2,c-h2); high=min(c,a-e,h2-e)
  smax=pred(low,high,lambda s:F(n-2,s+e)<=a-s-e)
  smin=-pred(-high,-low,lambda u:F(n-2,a+u-e)+a+u-e<=c+h)
  assert smin==smax,(n,k,smin,smax)
  s=smax; ss=a-s-e
  if not e: assert F(n-2,s+1)==ss
  # p=ss-d-1, u=c+h-2*ss+d+1
  hm=2**(n-3); low=max(0,ss-hm-1,s-(c-s));high=min(s,ss-1,hm-1)
  xmax=pred(low,high,lambda d:F(n-3,d+1)<=ss-d-1)
  xmin=-pred(-high,-low,lambda u:F(n-3,ss+u-1)<=c+h-2*ss-u+1)
  assert xmin==xmax,(n,k,xmin,xmax)
  d=xmax; p=ss-d-1;r=s-d;l=c-s-r; u=c+h-2*p-d-1
  assert F(n-3,d+1)==p and F(n-3,p)==u
  T.append((k,d+1,p,r,l,u))
 return T
if __name__=='__main__':
 from sys import argv
 for n in range(10,int(argv[1])+1):
  try:
   t=top(n)
   print(n,H(n),t[:6],flush=True)
  except AssertionError as e: print('failed',n,e);break
