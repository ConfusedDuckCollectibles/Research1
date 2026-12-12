"""Independent exact real-root enumeration for the 57-point Weil candidate audit."""
from itertools import product
from fractions import Fraction
from math import comb,lcm,gcd
import sympy as S
X=S.symbols('x')
def prim(g):
 L=lcm(*(x.denominator for x in g));r=[int(L*x) for x in g]
 while r and not r[0]:r.pop(0)
 t=gcd(*r)
 return tuple(x//t for x in r) if t else ()
def rem(f,g):
 f=[Fraction(x) for x in f]
 for j in range(len(f)-len(g)+1):
  c=f[j]/g[0]
  for k,x in enumerate(g):f[j+k]-=x*c
 return prim(tuple(-x for x in f[len(f)-len(g)+1:]))
def sturm(f):
 s=[f,tuple(x*(len(f)-i-1) for i,x in enumerate(f[:-1]))]
 while True:
  z=rem(s[-2],s[-1])
  if not z:break
  s.append(z)
 return s
def normsign(a,b):
 if not a:return (b>0)-(b<0)
 if not b:return (a>0)-(a<0)
 if (a>0)==(b>0):return (a>0)-(a<0)
 return ((a>0)-(a<0)) if a*a>76*b*b else ((b>0)-(b<0))
def sign(f):
 a=b=0
 for c in f:a,b=35*a-304*b+c,35*b-4*a
 return normsign(a,b)
def var(ys):
 l=[x for x in ys if x and x!=0]
 return sum(x*y<0 for x,y in zip(l,l[1:]))
def realok(f):
 s=sturm(f)
 return var(sign(w) for w in s)-var(w[0] for w in s)==len(f)-len(s[-1])
def shift(transform,a,i):
 # a times 4^i (z-3)^(5-i), descending coefficients
 return [v+(a*4**i*comb(5-i,j-i)*(-3)**(j-i) if j>=i else 0) for j,v in enumerate(transform)]
def gen(H,z,i):
 if i==6:
  if realok(tuple(z)):yield H
  return
 limit=(comb(5,i)*27**i)//5**i
 s=(-1)**i
 for e in range((s*z[i])%(4**i),limit+1,4**i):
  a=(s*e-z[i])//4**i
  yield from gen(H+[a],shift(z,a,i),i+1)
def tracepoly(h,k):
 f=S.Poly(sum(c*(X+8)**(5-i) for i,c in enumerate(h)),X)
 sym=[1]+list(map(int,f.all_coeffs()[1:]))
 P=[5]
 for j in range(1,k+1):
  P.append(-j*sym[j]-sum(sym[i]*P[j-i] for i in range(1,j)))
 def traces(t,k):
  a,b=2,t
  for i in range(2,k+1):a,b=b,t*b-19*a
 return f
def reduced_resultant(f,g):
 u,v,r=S.gcdex(f,g)
 assert r==1
 return lcm(*(int(S.denom(c)) for c in u.all_coeffs()+v.all_coeffs()))
ROOT=[0]*6
ans=list(gen([1,-3],shift(shift(ROOT,1,0),-3,1),2))
print('Total real polynomials',len(ans))
for h in ans:
 f=S.Poly.from_list(h,X);fac=f.factor_list()[1]
 bad=False
 for masks in range(1,(1<<len(fac))-1):
  u=v=S.Poly(1,X)
  for i,(factor,e) in enumerate(fac):
   if masks>>i&1:u*=factor
   else:v*=factor
  if reduced_resultant(u,v)==1:bad=True;break
 if not bad:print('not split by resultant-one',S.factor(f.as_expr()))
