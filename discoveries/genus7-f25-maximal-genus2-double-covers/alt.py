from gen import *
from functools import lru_cache
from math import comb
@lru_cache(None)
def other_bases(u,v):
 d=len(u)-1;uw=gcd(u,F);uo=quo(u,uw);o=len(uo)-1;U=Dot(uo,uo)
 if o:
  fits=[]
  for w in product(range(25),repeat=o):
   y=Plus(v,Dot(uo,tr(w)))
   if not rem(Minus(Dot(y,y),F),U):fits.append(y)
  assert len(fits)==1
  V=fits[0]
 else:V=()
 # Use a triangular change of basis, not just the same columns.
 bs=[(Dot(U,(0,)*i+(1,)),()) for i in range(5-o)]
 for i in range(2+o):
  b=(0,)*i+(1,);bs.append((rem(Dot(V,b),U),b))
 for i in range(1,len(bs)):
  a,b=bs[i];c,d0=bs[i-1];bs[i]=(Plus(a,Scal(c,eta)),Plus(b,Scal(d0,eta)))
 return uw,uo,bs
def coeff(p,a,j):
 return Ev(tr(M[c][comb(i,j)%5] for i,c in enumerate(p) if i>=j),a)
@lru_cache(None)
def terms(a,b):
 # Use binomial series for y/y(a) to fourth order.
 f=tr([0]+[M[coeff(F,a,k)][inv(Ev(F,a))] for k in range(1,5)])
 p=(1,);R=(1,);k=1;binom=1; half=inv(2)
 while k<=4:
  p=Dot(p,f)[:5]
  binom=M[binom][M[sub(half,k-1)][inv(k)]]
  R=Plus(R,Scal(p,binom))
  k+=1
 R=Scal(R,b)
 assert (Dot(R,R)+ (0,)*5)[:5]==tuple(coeff(F,a,k) for k in range(5)),(a,b,R,F)
 return (R+(0,)*5)[:5]
def ev(g,h,u,v,uw,uo,P):
 d=len(u)-1;o=len(uo)-1
 if P is None:return M[g[4+o] if len(g)>4+o else 0][power(eta,(d-4)%24)]
 a,b=P
 if b==0:
  z=Ev(g,a)
  W=uw
  if Ev(uw,a)==0:return M[M[z][coeff(F,a,1)]][inv(Ev(quo(W,lin(a)),a))]
  return M[z][inv(Ev(W,a))]
 j=0;tmp=uo
 while not Ev(tmp,a):
  tmp=quo(tmp,lin(a));j+=1
 n=2*j if j and Ev(v,a)!=b else 0
 if not n:value=A[Ev(g,a)][M[Ev(h,a)][b]]
 else:
  Y=terms(a,b)
  ff=[Plus((coeff(g,a,i),),()) for i in range(n+1)]
  R=Plus(tuple(c[0] if c else 0 for c in ff),Dot(tuple(coeff(h,a,i) for i in range(n+1)),Y))
  assert not any(R[:n])
  value=R[n] if len(R)>n else 0
 return M[value][inv(Ev(uw,a))] # discarded only square factors in the denominator
