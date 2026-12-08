from math import comb
import sympy as s
P=29
x=s.Symbol('x')
cand={tuple(map(int,l.split()[:5])):tuple(map(int,l.split()[5:])) for l in open('g2ext.out')}
reps=[]
for ff in sorted(cand,key=lambda v:-cand[v][0]):
 if ff not in cand:continue
 N,N2=cand[ff];f=list(ff)+[0,1];poly=s.Poly(sum(k*x**i for i,k in enumerate(f)),x,modulus=P)
 issq=s.gcd(poly,poly.diff()).degree()==0
 orbit=set()
 for a in range(P+1):
  for b in range(1,P):
   g=([f[i]*pow(b,i,P)%P for i in range(7)] if a==P else [sum(f[i]*comb(i,6-j)*pow(a,i-6+j,P)*pow(b,6-j,P) for i in range(6-j,7))%P for j in range(7)])
   if not g[6]:continue
   d=-g[5]*pow(6*g[6],-1,P)%P
   h=tuple(sum(g[i]*comb(i,j)*pow(d,i-j,P) for i in range(j,7))*pow(g[6],-1,P)%P for j in range(5))
   orbit.add(h)
 for h in orbit:
  if h not in cand: raise RuntimeError((h,len(orbit),ff))
  del cand[h]
 if issq:
  print('representative',ff,N,N2,'orbit',len(orbit))
  reps.append((ff,N,N2,len(orbit)))

assert set(reps)=={((1,0,13,0,13),50,758,196),((0,1,23,15,17),49,775,812),((0,1,5,28,18),48,790,784),((1,1,11,8,4),48,790,840)}
