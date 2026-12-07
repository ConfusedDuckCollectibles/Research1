from flint import arb,acb,acb_mat,ctx
from itertools import product
from period import hmat,symp,W
import sys
ctx.prec=340
I=acb(0,1);root=arb(43).sqrt();w=(1+I*root)/2
q=(2*w).exp_pi_i()
Q=abs(q).upper()
nn=14
E4=1+240*sum(sum(d**3 for d in range(1,n+1) if n%d==0)*q**n for n in range(1,nn+1))
eBound=240*(nn+1)**4*Q**(nn+1)/(1-Q*(arb(nn+2)/(nn+1))**4)
E4+=acb(arb(0,eBound.upper()),arb(0,eBound.upper()))
# Check the rational singular modulus via the product for modular discriminant.
Delta=q
for n in range(1,nn+1):Delta*=(1-q**n)**24
tailLog=24*Q**(nn+1)/(1-Q)/(1-Q**(nn+1))
tailProd=tailLog.exp()-1
Delta*=1+acb(arb(0,tailProd.upper()),arb(0,tailProd.upper()))
j=E4**3/Delta
assert int(j.real.unique_fmpz())==-884736000 and int(j.imag.unique_fmpz())==0
print('modular j at (1+sqrt(-43))/2', j,flush=True)
L=int(sys.argv[1]) if len(sys.argv)>1 else 20
lam=arb(2)/5
a=arb.pi()*lam/4
S=1+2*(-a).exp()/(1-(-3*a).exp())
tail=4*(2*(-a*(L+1)**2).exp()/(1-(-a*(2*L+3)).exp()))*S**3
classes=tuple(map(int,sys.argv[2:]))
for k,H in hmat():
 if classes and k not in classes:continue
 P,T=symp(H,17 if k==28 else 18)
 Ar=lambda M:acb_mat([[int(z.subs(W,0))+int(z.expand().coeff(W,1))*w for z in row] for row in M.tolist()])
 A=Ar(P[:,:4]);Z=A.inv()*Ar(P[:,4:])
 for n in range(1,5):
  B=acb_mat([[Z[i,j].imag-(lam if i==j else 0) for j in range(n)] for i in range(n)])
  assert B.det().real>0
 d=[[((Z[k,k]*x*x)/4).exp_pi_i() for x in range(L+1)] for k in range(4)]
 e={(i,j):[((Z[i,j]*k)/2).exp_pi_i() for k in range(-L*L,L*L+1)] for i in range(4) for j in range(i+1,4)}
 bucket=[acb(0) for _ in range(256)];bucket[0]=acb(1)
 for i in range(L+1):
  for j in range(-L if i else 0,L+1):
   B=d[0][i]*d[1][abs(j)]*e[0,1][i*j+L*L]
   for k0 in range(-L if i or j else 0,L+1):
    C=B*d[2][abs(k0)]*e[0,2][i*k0+L*L]*e[1,2][j*k0+L*L]
    a=(i%4)*64+(j%4)*16+(k0%4)*4; b=((-i)%4)*64+((-j)%4)*16+((-k0)%4)*4
    for l in range(-L if i or j or k0 else 1,L+1):
      v=C*d[3][abs(l)]*e[0,3][i*l+L*L]*e[1,3][j*l+L*L]*e[2,3][k0*l+L*L]
      bucket[a+l%4]+=v;bucket[b+(-l)%4]+=v
 th8=[]
 err=acb(arb(0,tail.upper()),arb(0,tail.upper()))
 for alpha,beta in product(range(16),repeat=2):
   if (alpha&beta).bit_count()%2:continue
   t=acb(0)
   for idx,v in enumerate(bucket):
    z=[(idx>>(2*j))&3 for j in range(4)]
    if sum((x&1)<<j for j,x in enumerate(z))!=alpha:continue
    phase=sum(x*((beta>>j)&1) for j,x in enumerate(z))
    t+=v*(1,I,-1,-I)[phase%4]
   th8.append((t+err)**8)
 val=(16*sum(z*z for z in th8)-sum(th8)**2)*(41280/E4)**8/A.det()**8
 v=2*val.imag/root;u=val.real-v/2
 av=int(u.unique_fmpz());bv=int(v.unique_fmpz())
 print(k,av,bv,(av+10*bv)%101,(av+92*bv)%101,flush=True)
