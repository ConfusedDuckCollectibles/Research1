from triangle import Delta,add
from collections import Counter
p=101
M=lambda x:x%p
iv=lambda x:pow(x,-1,p)
sq=Counter(x*x%p for x in range(p))
four=Counter(x**4%p for x in range(p))
P=[(x,y) for x in range(p) for y in range(p) if M(y*y-x**3-x-35)==0]
assert len(P)==120 and not any(y==0 for x,y in P)
def vert(x,X):return (1,1) if x==X else (0,M(x-X))
def miller(A,B,Q):
 if A is None or B is None:return (0,1)
 a,b=A;c,d=B;x,y=Q
 C=add(A,B)
 if C is None:return vert(x,a)
 k=M((3*a*a+1)*iv(2*b) if A==B else (d-b)*iv(c-a))
 lv=M(y-b-k*(x-a))
 if lv:ordl=0
 else:
  y1=M((3*x*x+1)*iv(2*y));lv=M(y1-k);ordl=1
  if not lv:
   y2=M((3*x-y1*y1)*iv(2*y));lv=y2;ordl=2
   if not lv:lv=M((1-2*y1*y2)*iv(2*y));ordl=3
 vord,v=vert(x,C[0])
 assert lv
 return ordl-vord,M(lv*iv(v))
cnt=Counter()
for A in Delta:
 vals=[]
 for Q in P:
  if Q==A:continue
  B=A;t=1;s=0
  for j in range(120):
   a,b=miller(A,B,Q);s+=a;t=M(t*b);B=add(A,B)
  assert B is None and s==0 and t
  # Independently compose the same divisor using a binary addition chain.
  C=None;v=1;r=0
  for digit in bin(121)[2:]:
   c,e=miller(C,C,Q);r=2*r+c;v=M(v*v*e);C=add(C,C)
   if digit=="1":
    c,e=miller(C,A,Q);r+=c;v=M(v*e);C=add(C,A)
  assert C is None and (r,v)==(s,t)
  vals.append(t)
 for d in range(1,p):
  n=2+sum(four[M(d*v)] for v in vals)
  cnt[n]+=1
print('order four genus 2 quotient',sorted(cnt.items()))
assert cnt[178]==0
cnt=Counter()
for a in range(p):
 for d in range(1,p):
  if sq[d]!=2:continue
  n=1
  for x in range(p):
   F=M(d*(x**3+x+35))
   n+=sq[F] if x==a else four[M(F*(x-a)**2)]
  cnt[n]+=1
print('order four genus 1 quotient',sorted(cnt.items()))
assert cnt[178]==0
