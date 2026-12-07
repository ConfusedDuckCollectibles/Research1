from flint import arb,acb,acb_mat,ctx
from period import hmat,symp,W
from itertools import product
import sys
ctx.prec=320
picks={15:5,17:10,24:10,25:2,28:18,29:3}
I=acb(0,1); R=arb(43).sqrt()
w=(1+I*R)/2
lam=arb(2)/5
L=int(sys.argv[1]) if len(sys.argv)>1 else 14
a=arb.pi()*lam/2
s=1+2*(-a).exp()/(1-(-3*a).exp())
tail=4*(2*(-a*(L+1)**2).exp()/(1-(-a*(2*L+3)).exp()))*s**3
def arbmat(S):
 return acb_mat([[int(v.subs(W,0))+int(v.expand().coeff(W,1))*w for v in row] for row in S.tolist()])
def power(q,n):
 return {i:q**i for i in range(-n,n+1)}
print('cutoff',L,'theta tail',tail,flush=True)
# c4 = -48*a4 for the LMFDB minimal model; E4=(theta2^8+theta3^8+theta4^8)/2.
t=acb(0).modular_theta(w)
E4=(t[1]**8+t[2]**8+t[3]**8)/2
for label,H in hmat():
 if len(sys.argv)>2 and label not in set(map(int,sys.argv[2:])):continue
 P,T=symp(H,picks[label])
 U,V=arbmat(P[:,:4]),arbmat(P[:,4:])
 Z=U.solve(V)
 assert all((Z[i,j]-Z[j,i]).contains(0) for i in range(4) for j in range(4))
 for r in range(1,5):
  assert acb_mat([[Z[i,j].imag-(lam if i==j else 0) for j in range(r)] for i in range(r)]).det().real>0
 diag=[[((Z[j,j]*n*n)/2).exp_pi_i() for n in range(L+1)] for j in range(4)]
 off={(i,j):{n:(Z[i,j]*n).exp_pi_i() for n in range(-L*L,L*L+1)} for i in range(4) for j in range(i+1,4)}
 theta=[acb(0) for _ in range(16)]; theta[0]=acb(1)
 # Sum one representative of z and -z.
 for x in range(0,L+1):
  for y in range(-L if x else 0,L+1):
   F=diag[0][x]*diag[1][abs(y)]*off[0,1][x*y]
   for z in range(-L if x or y else 0,L+1):
    G=F*diag[2][abs(z)]*off[0,2][x*z]*off[1,2][y*z]
    v=(x&1)*8+(y&1)*4+(z&1)*2
    for u in range(-L if x or y or z else 1,L+1):
     theta[v+(u&1)]+=G*diag[3][abs(u)]*off[0,3][x*u]*off[1,3][y*u]*off[2,3][z*u]*2
 theta=[a+acb(arb(0,tail.upper()),arb(0,tail.upper())) for a in theta]
 fourth=[]
 for a in range(16):
  for b in range(16):
   if (a&b).bit_count()%2:continue
   sq=sum((-1 if (b&j).bit_count()%2 else 1)*theta[j]*theta[j^a] for j in range(16))
   fourth.append(sq**4)
 assert len(fourth)==136
 raw=16*sum(x*x for x in fourth)-sum(fourth)**2
 val=raw*(41280/E4)**8/U.det()**8
 print('class',label,'intrinsic raw J',val, flush=True)
 beta=2*val.imag/R; alpha=val.real-beta/2
 print('integral coords',alpha.unique_fmpz(),beta.unique_fmpz(),flush=True)
