from glues import *
from field3 import *
from ast import literal_eval
from collections import Counter
def pp(poly):
 g=S.Poly((4**poly.degree())*poly.as_expr().subs(X,(X-2)/4),X)
 return [int(i)for i in g.all_coeffs()]
def result(f):
 g=f*S.Poly(X+2,X)
 fac=[z for z,m in g.factor_list()[1]]
 for mask in range(1,1<<len(fac)-1):
  u=v=S.Poly(1,X)
  for i,r in enumerate(fac):
   if mask>>i&1:u*=r
   else:v*=r
  if abs(u.resultant(v))==1:return True
 return glues(f)
h=Counter()
for l in open('two'+str(mod)+'.txt'):
 if not l.startswith('SURV '):continue
 key,f,br,c,miller,chord,n1,n2=literal_eval(l[5:])
 sign,w,rt=key
 p1=(32-w-n1)//2;p2=(690-w*w-n2)//2
 allowed=[g for g in polys(p1,p2,3) if not result(g)]
 if not allowed:
  h['gluing',key,n1,n2]+=1;continue
 pts=curve_points(f)
 va=over(K,A,M,I,N,roots)(f)[4](br,miller,chord,pts,4 if rt else 0)
 z={P:v for P,v in zip(pts,va) if v is not None}
 def tau(p):
  x,y=p;return (None,neg[y]) if x is None else (neg[x],y)
 m=next(k for k in z if tau(k) in z)
 if mul[mul[c][c]][mul[z[m]][z[tau(m)]]] not in cube:
  h['lift',key,n1,n2]+=1;continue
 poly=None if rt else (N[A[br[0][0]][br[1][0]]],M[br[0][0]][br[1][0]])
 if poly is not None:assert all(u<25 for u in poly)
 vv=over(F3,A3,M3,Inv(),Neg(),sqrts)(f)[4](br,miller,chord,curve_points(f,F3,M3,A3,sqrts),4 if rt else 0,poly)
 ans=(4 if rt else 0)+sum(r3[prod(c,v)]for v in vv if v is not None)
 both=[]
 for g in allowed:
  _,b,d,e=pp(g)
  p3= -b**3+3*b*d-3*e-75*p1
  answer=15626-234-(w**3-75*w)-2*p3
  if answer==ans:both.append(str(g.as_expr()))
 if both:assert both==["u**3 + 4*u**2 + 4*u"]
 if both:
  h['remain',key,n1,n2,ans]+=1
  print('REMAIN',key,f,br,c,miller,chord,n1,n2,ans,both,flush=True)
 else:h['third',key,n1,n2,ans]+=1
for x,n in sorted(h.items()):print('SUMMARY',x,n,flush=True)
assert sum(n for key,n in h.items() if key[0]=='remain')==8
assert {k[1:] for k in h if k[0]=='remain'}=={((-1,-6,2),58,802,14506),((1,-6,2),58,802,14506)}
