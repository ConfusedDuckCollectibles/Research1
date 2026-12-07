from itertools import product
p=101
def f(x,a,b,c,t,D):
 u,v=x
 mod=lambda z:z%p
 return D*mod(u**3+u*v*v+v**3)*mod(u**3+a*u*u*v+b*u*v*v+c*v**3)%p
def add(P,Q):
 if P is None:return Q
 if Q is None:return P
 x,y=P;z,w=Q
 if x==z and (y+w)%p==0:return None
 t=((3*x*x+1)*pow(2*y,-1,p) if P==Q else (w-y)*pow(z-x,-1,p))%p
 v=(t*t-x-z)%p
 return v,(t*(x-v)-y)%p
Delta=set()
for a,b,c,t,A,B,C,E in [(6,18,88,38,1,43,9,100),(37,53,32,-38,1,17,14,100),(95,54,86,38,1,28,73,100)]:
 fix=[x for x in range(p) if (A*x+B-x*(C*x+E))%p==0]
 assert len(fix)==2
 r,s=fix
 # old x=(r+s*z)/(1+z)
 u0=[f((r+s*z,1+z),a,b,c,t,1 if t>0 else 2) for z in range(p)]
 # In this chart the two lifts have y sign + and − separately; binary sextic even.
 assert all(u0[z]==u0[-z] for z in range(p))
 F=[[pow(z,2*j,p) for j in range(4)]+[u0[z]] for z in range(4)]
 for i in range(4):
  j=next(j for j in range(i,4) if F[j][i]);F[i],F[j]=F[j],F[i]
  k=pow(F[i][i],-1,p);F[i]=[v*k%p for v in F[i]]
  for j in range(4):
   if j!=i:
    k=F[j][i];F[j]=[(u-k*v)%p for u,v in zip(F[j],F[i])]
 pol=[r[-1] for r in F]
 assert all(sum(pol[j]*pow(x,2*j,p) for j in range(4))%p==u0[x] for x in range(p))
 for D,C,B,A in (pol,pol[::-1]):
  # y^2=A x^3+B x^2+C x+D. X=A*x+B/3, Y=A*y.
  inv3=pow(3,-1,p)
  aa=(A*C-B*B*inv3)%p
  bb=(A*A*D-A*B*C*inv3+2*B**3*pow(27,-1,p))%p
  scales=[u for u in range(1,p) if u**4%p==aa and 35*u**6%p==bb]
  assert len(scales)==2
  for u,z in product(scales,[z for z in range(p) if z*z%p==D]):
   P=(B*inv3*pow(u,-2,p)%p,A*z*pow(u,-3,p)%p)
   assert (P[1]**2-P[0]**3-P[0]-35)%p==0
   Delta.add(add(P,P))
print('Delta',sorted(Delta),'triangles',[(P,Q,add(P,Q)) for P,Q in product(Delta,repeat=2) if add(P,Q) in Delta])
