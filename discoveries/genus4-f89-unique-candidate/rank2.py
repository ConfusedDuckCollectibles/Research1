from itertools import product,combinations
from classify import span,basis,bits,inner
from math import isqrt
import sympy as sy

def math_inner(H,x,y):
 ur=x[:2];ui=x[2:];vr=y[:2];vi=y[2:]; a,b=0,0
 for i,j in product(range(2),repeat=2):
  hr,hi=H[i][j];u=hr*vr[j]-2*hi*vi[j];v=hr*vi[j]+hi*vr[j]
  a+=ur[i]*u+2*ui[i]*v;b+=ur[i]*v-ui[i]*u
 return a,b
SP={span(B) for k in range(3) for B in combinations(range(1,4),k)}
for H in [[[(1,0),(0,0)],[(0,0),(1,0)]],[[(2,0),(1,1)],[(1,-1),(2,0)]]]:
 e=[tuple(int(i==j) for i in range(4)) for j in range(4)]
 g=sy.Matrix([[math_inner(H,u,v)[0] for v in e] for u in e]);assert g.det()==4
 rai=g.inv()
 rr=[range(-isqrt(int(2*rai[i,i])),isqrt(int(2*rai[i,i]))+1) for i in range(4)]
 short={d:{bits(x) for x in product(*rr) if math_inner(H,x,x)[0]==d} for d in (1,2)}
 for W in SP:
  u=basis(W)
  def pair(x,y):return math_inner(H,[x&1,x>>1,0,0],[y&1,y>>1,0,0])
  U={y for y in range(4) if all(pair(x,y)[0]%2==0 for x in W)}
  if W&U!={0}:continue
  v=basis(U);out=[]
  for t in product(U,repeat=len(v)):
   if any((pair(v[i],v[j])[1]+pair(v[i],t[j])[0]-pair(t[i],v[j])[0])%2
          for i in range(len(v)) for j in range(i+1,len(v))):continue
   V=span([x<<2 for x in u]+[a+(b<<2) for a,b in zip(v,t)])
   d=min([dd for dd in (1,2) if V&short[dd] or any((x&3) in W for x in short[dd])] +[3])
   out.append(d)
  print(H,W,U,out)
  assert max(out)<=2
