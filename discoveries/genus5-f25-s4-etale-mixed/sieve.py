from filter import quartics
from base2 import torsion
from collections import Counter
from sympy import Poly,ZZ,symbols
from sympy.polys.factortools import dup_zz_hensel_lift
x=symbols('x')
from functools import lru_cache
def frobtrace(q,t,n):
 a,b=2,t
 for _ in range(n):a,b=b,t*b-q*a
 return a
E=[0]+[25**j+1-frobtrace(25,-6,j)for j in range(1,5)]
C=[0]+[E[j]-8*(-5)**j for j in range(1,5)]
def div(n,d):
 if n%d:raise ValueError((n,d))
 return n//d

def s3(ns,parts):
 R=[0]+[(E[i]+ns[i-1])//2 for i in range(1,5)]
 h=[None]
 for j in range(1,5):
  er,wr,rr=E[j],E[j],R[j]
  for i in range(1,j):
   if j%i:continue
   a,b,c,f=h[i]
   k=j//i
   er-=i*(a+b+c+f)
   wr-=i*(2*a+(2 if k%2==0 else 0)*b+2*c+2*f)
   rr-=i*(3*a+(3 if k%2==0 else 1)*b+(3 if k%3==0 else 0)*c+f)
  f=parts.count(j)
  try:
   tot=div(er,j)-f
   b=tot-(div(div(wr,j),2)-f)
   a=div(div(rr,j)-b-f,3)
   c=tot-a-b
  except ValueError:return
  if min(a,b,c,f)<0:return
  h.append((a,b,c,f))
 return h

def choose(s,a,b):
 if s%2:return ()
 S=s//2
 lo=max(0,S-2*a);hi=min(b,S)
 return range(lo+((S-lo)&1),hi+1,2)
def s4(ns,parts):
 h=s3(ns,parts)
 if not h:return False
 def go(j, prev):
  if j==5:return True
  s=C[j]
  for i in range(1,j):
   if j%i:continue
   a,b,c,f=h[i]
   k=j//i;w,v=prev[i]
   s-=i*((w if k%2 else 4*a+(4*v if k%4==2 else 4*b))+(4 if k%3==0 else 1)*c+2*f)
  a,b,c,f=h[j]
  if s%j:return False
  s=s//j-c-2*f
  return any(go(j+1,prev+[(s,v)]) for v in choose(s,a,b))
 return go(1,[None])
@lru_cache(None)
def coeffs(ns):
 n1,n2,n3,n4=ns
 assert all((E[j]-ns[j-1])%2==0 for j in range(1,5))
 p1,p2,p3,p4=[(E[j]-ns[j-1])//2 for j in range(1,5)]
 a=(p1-8)//2;b=(p2+216-4*p1)//4;e=(a*a-b)//2
 for c,d in quartics(p1,p2):
  s3=a**3-3*a*e-3*c
  t3=8*(s3+3*b+3*a+4)
  if t3-75*p1!=p3:continue
  s4=a*s3-e*b-c*a-4*d
  t4=16*(s4+4*s3+6*b+4*a+4)
  if t4-100*(p2+200)+5000!=p4:continue
  return (1,-a,e,c,d)
 return None
def frob_mod2(coeff):
 f=Poly.from_list(coeff,x,domain=ZZ)*Poly(x+4,x,domain=ZZ)
 a=list(map(int,f.all_coeffs()))
 k=next(i for i,j in enumerate(a[::-1]) if j%2)
 m=5-k
 if m>2:return False,'odd block rank'
 if m==2:
  v,w=dup_zz_hensel_lift(2,a,[[1]+[0]*k,[t%2 for t in a[:m+1]]],k,ZZ)
  if any(int(t)%(1<<i) for i,t in enumerate(v)):return False,'even block not twice integral'
 return True,'pass'
def main(file):
 mod=int(file.rsplit(".",1)[0][-1])
 co=Counter()
 for l in open(file):
  v=l.split()
  if v[:3]==['FOURTH','THIRD','PASS']:
   parts=(4,) if int(v[3])==0 else (1,3); ns=tuple(map(int,v[11:13]+v[-2:]))
  elif v[:3]==['FOURTH','THIRD','LOW']:
   parts={0:(2,2),2:(1,1,2),4:(1,1,1,1)}[int(v[3])];ns=tuple(map(int,v[7:9]+v[-2:]))
  else:continue
  a,T=int(v[4]),int(v[6])
  if not torsion(a,T,mod):
   co[parts,'base not full 2-torsion']+=1
   continue
  f=coeffs(ns);assert f,(v,ns)
  ok2,why=frob_mod2(f)
  key=(parts,ns,f)
  if not ok2:
   co[parts,'Torsion '+why]+=1;print("FAIL",key,why,flush=True);continue
  if not s4(ns,parts):
   co[parts,'S4 orbit']+=1;print("FAIL",key,"orbit",flush=True);continue
  co[parts,'pass']+=1
  print("STILL",key,l.rstrip(),flush=True)
 print('TOTAL',sorted(co.items()),flush=True)
if __name__=='__main__':
 import sys
 for f in sys.argv[1:]:main(f)
