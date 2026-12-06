import sympy as S
from collections import Counter
x,y=S.symbols('x y')
out=Counter()
for L in open('biell50.tsv'):
 a,b,top,c0,c1,c2,c3,c4,z,n=map(int,L.split())
 G=x**3+a*x+b
 A=c0+c1*x+c3*x*x+z*x**3
 B=c2+c4*x
 f=A+B*y
 df=2*y*S.diff(A,x)+2*G*S.diff(B,x)+S.diff(G,x)*B
 g=S.groebner([y*y-G, f,df],y,x,modulus=19)
 good=tuple(g)==(1,)
 if good:print('GO',a,b,top,c0,c1,c2,c3,c4,z,n,flush=True)
 # independent: inspect affine norm squarefreeness and only check repeated factors in quotient algebra.
 norm=S.Poly(A*A-G*B*B,x,modulus=19)
 P=S.gcd(norm,norm.diff())
 bad=False
 for p,v in S.factor_list(P)[1]:
  p=p.as_expr()
  ps=set()
  # Polynomial elimination of the y-linear pair; covers no y coefficient and branch poles.
  rr=S.rem(B,p,x,domain=S.GF(19))
  if rr==0:
   if S.rem(A,p,x,domain=S.GF(19))!=0:continue
   ay=S.rem(2*S.diff(A,x),p,x,domain=S.GF(19)); d0=S.rem(2*G*S.diff(B,x)+S.diff(G,x)*B,p,x,domain=S.GF(19))
   if ay==0:
    bad=(d0==0)
   else:
    bad=(S.rem(d0*d0-ay*ay*G,p,x,domain=S.GF(19))==0)
  else:
   bad=(S.rem(2*(-A)*S.diff(A,x)+B*(2*G*S.diff(B,x)+S.diff(G,x)*B),p,x,domain=S.GF(19))==0)
  if bad:break
 assert bad!=good,(L,g,norm,P,bad)
 out[good,n]+=1
print('exact double cover normalizations',out)
