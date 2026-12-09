from sympy import Symbol, factor_list, gcdex, Poly, prod, ilcm, degree, solve, sympify, factor, expand
from math import isqrt
from collections import Counter
from functools import lru_cache
import sys
x=Symbol('x')
N=87
@lru_cache(None)
def rr(f,g):
 a,b,d=gcdex(f,g,x)
 assert d==1
 return ilcm(*([c.q for z in [a,b] for c in Poly(z,x).all_coeffs()]+[1,1]))
@lru_cache(None)
def numbers(f):
 d=int(degree(f,x))
 P=Poly(expand(x**d*f.subs(x,x+25/x+10)),x)
 c=P.all_coeffs();s=[0]
 for n in range(1,7):
  s.append(-(n*c[n] if n<=2*d else 0)-sum(c[k]*s[n-k] for k in range(1,min(n-1,2*d)+1)))
 pts=[0]+[25**n+1-s[n] for n in range(1,7)]
 cl=pts[:]
 for n in range(1,7):
  cl[n]=(cl[n]-sum(j*cl[j] for j in range(1,n) if n%j==0))
  assert cl[n]%n==0
  cl[n]//=n
 return pts,cl

def double(p,f,d=None):
 h=degree(f,x)
 branch=16-4*h
 if h==4 and N%2:return False
 if h>4:return False
 if d and d!=2**(h-(branch==0)):return False
 pt,fc=numbers(f)
 if 2*pt[1]<N or min(fc)<0:return False
 _,pc=numbers(p)
 def sub(n,left,inert):
  if n==len(fc):return True
  low=inert[n//2] if n%2==0 else 0
  for r in range(min(fc[n],left//n)+1):
   z=pc[n]-low-r
   if z>=0 and z%2==0 and (i:=fc[n]-r-z//2)>=0 and sub(n+1,left-r*n,inert+[i]):return True
  return False
 return sub(1,branch,[0])

def eval_case(p):
 facts=factor_list(p,x)[1]
 parts=[]
 for k in range(1,(1<<len(facts))-1):
  a=[(f,e) for j,(f,e) in enumerate(facts) if k>>j&1]
  b=[(f,e) for j,(f,e) in enumerate(facts) if not k>>j&1]
  aa=prod(f for f,e in a);bb=prod(f for f,e in b)
  A=prod(f**e for f,e in a);B=prod(f**e for f,e in b)
  r=rr(aa,bb)
  if r==1:return "split",[]
  if degree(A,x)==1 and r*int(numbers(A)[0][1])<N:return "elliptic",[]
  if r==2 and k < (1<<(len(facts)-1)):
   orient=[f for f in (A,B) if double(p,f)]
   if not orient:return "involution",[]
   parts.extend(("double-cover",factor(f)) for f in orient)
 if all(f!=x for f,e in facts):return "no-maximal",parts
 a=next(e for f,e in facts if f==x)
 B=prod(f**e for f,e in facts if f!=x)
 r=abs(int(prod(f.subs(x,0) for f,e in facts if f!=x)))
 C=abs(int(B.subs(x,0)))
 out=[]
 for d in range(2,isqrt(C)+1):
  if C%(d*d) or any(r%k for k,e in factor_list_int(d)):continue
  if d==2:
   if not (double(p,x**a,d) or double(p,B,d)):continue
  if degree(B,x)==1 and d*numbers(B)[0][1]<N:continue
  if degree(B,x)==2 and d<=3:continue
  if a==4 and d==3:continue
  out.append(d)
 return ("remaining" if out else "determinant"),[(a,factor(B),out),*parts] if out else []
def factor_list_int(a):
 from sympy import factorint
 return factorint(a).items()
result=Counter()
for row in open(sys.argv[1]):
 if not row.startswith("x**7"):continue
 p=sympify(row.partition(' [')[0]); k,info=eval_case(p);result[k]+=1
 if k in ("remaining","no-maximal"):print(factor(p), k, info)
print(sum(result.values()),result)
