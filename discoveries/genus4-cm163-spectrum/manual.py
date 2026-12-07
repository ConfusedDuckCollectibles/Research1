from flint import arb,acb,acb_mat,ctx
from period163 import hmat,symp,W
from concurrent.futures import ProcessPoolExecutor
import sys, numpy as np
ctx.prec=448
w=(1+acb(0,1)*arb(163).sqrt())/2
def arbmat(S):
 return acb_mat([[int(v.subs(W,0))+int(v.expand().coeff(W,1))*w for v in row] for row in S.tolist()])
def sets(H,opts):
 for opt in opts:
  P,_=symp(H,opt);U,V=arbmat(P[:,:4]),arbmat(P[:,4:]);Z=U.solve(V)
  M=np.array([[float(Z[i,j].imag.mid()) for j in range(4)] for i in range(4)])
  approx=min(np.linalg.eigvalsh(M))
  yield (approx,opt,U,Z)
def one(job):
 label,H,method=job
 # Choose among exact symplectic bases; the approximate search does not serve
 # as a certificate. Sylvester's criterion is tested with ball arithmetic.
 choices=sets(H,(0,1,2,3,4,5) if method==1 else (12,13,14,15,16,17) if method==2 else (24,25))
 approx,opt,U,Z=max(choices,key=lambda x:x[0])
 height=max(1,int(approx*90))
 lam=arb(height)/100
 assert all((Z[i,j]-Z[j,i]).contains(0) for i in range(4) for j in range(4))
 for r in range(1,5):
  assert acb_mat([[Z[i,j].imag-(lam if i==j else 0) for j in range(r)] for i in range(r)]).det().real>0
 if method==3:
  # Independent FLINT all-characteristic theta evaluator, with its own
  # symplectic reduction and interval error estimation.
  t=Z.theta(acb_mat([[0]]*4))
  assert t.nrows()==1 and t.ncols()==256
  h=[t[0,i]**8 for i in range(256)]
  q=(2*w).exp_pi_i();Q=abs(q).upper();N=16
  E4=1+240*sum(sum(d**3 for d in range(1,n+1) if n%d==0)*q**n for n in range(1,N+1))
  r=240*(N+1)**4*Q**(N+1)/(1-Q*(arb(N+2)/(N+1))**4)
  E4+=acb(arb(0,r.upper()),arb(0,r.upper()))
  raw=(16*sum(x*x for x in h)-sum(h)**2)*(104372160/E4)**8/U.det()**8
  b=2*raw.imag/arb(163).sqrt();a=raw.real-b/2
  return label,int(a.unique_fmpz()),int(b.unique_fmpz()),opt,0,str(height)+"/100"
 a=arb.pi()*lam/(2 if method==1 else 4)
 S=1+2*(-a).exp()/(1-(-3*a).exp())
 L=8
 while True:
  tail=4*(2*(-a*(L+1)**2).exp()/(1-(-a*(2*L+3)).exp()))*S**3
  if tail<arb('1e-85'):break
  L+=1
 m=2 if method==1 else 4
 size=m**4
 diag=[[((Z[j,j]*n*n)/m).exp_pi_i() for n in range(L+1)] for j in range(4)]
 off={(i,j):{n:(Z[i,j]*n*2/m).exp_pi_i() for n in range(-L*L,L*L+1)} for i in range(4) for j in range(i+1,4)}
 theta=[acb(0) for _ in range(size)]; theta[0]=acb(1)
 for x in range(0,L+1):
  for y in range(-L if x else 0,L+1):
   F=diag[0][x]*diag[1][abs(y)]*off[0,1][x*y]
   for z in range(-L if x or y else 0,L+1):
    G=F*diag[2][abs(z)]*off[0,2][x*z]*off[1,2][y*z]
    v=(x%m)*m**3+(y%m)*m*m+(z%m)*m
    ov=((-x)%m)*m**3+((-y)%m)*m*m+((-z)%m)*m
    for u in range(-L if x or y or z else 1,L+1):
     B=G*diag[3][abs(u)]*off[0,3][x*u]*off[1,3][y*u]*off[2,3][z*u]
     if method==1:theta[v+u%m]+=B*2
     else:theta[v+u%m]+=B;theta[ov+(-u)%m]+=B
 err=acb(arb(0,tail.upper()),arb(0,tail.upper()))
 th8=[]
 if method==1:
  theta=[a+err for a in theta]
  for a in range(16):
   for b in range(16):
    if (a&b).bit_count()%2:continue
    sq=sum((-1 if (b&j).bit_count()%2 else 1)*theta[j]*theta[j^a] for j in range(16))
    th8.append(sq**4)
 else:
  I=acb(0,1)
  for a in range(16):
   for b in range(16):
    if (a&b).bit_count()%2:continue
    t=acb(0)
    for i,v in enumerate(theta):
     z=[(i>>(2*j))&3 for j in range(4)]
     if sum((x&1)<<j for j,x in enumerate(z))!=a:continue
     t+=v*(1,I,-1,-I)[sum(x*((b>>j)&1) for j,x in enumerate(z))%4]
    th8.append((t+err)**8)
 assert len(th8)==136
 if method==1:
  t=acb(0).modular_theta(w);E4=(t[1]**8+t[2]**8+t[3]**8)/2
 else:
  q=(2*w).exp_pi_i();Q=abs(q).upper();N=16
  E4=1+240*sum(sum(d**3 for d in range(1,n+1) if n%d==0)*q**n for n in range(1,N+1))
  r=240*(N+1)**4*Q**(N+1)/(1-Q*(arb(N+2)/(N+1))**4)
  E4+=acb(arb(0,r.upper()),arb(0,r.upper()))
 raw=(16*sum(x*x for x in th8)-sum(th8)**2)*(104372160/E4)**8/U.det()**8
 b=2*raw.imag/arb(163).sqrt();a=raw.real-b/2
 return label,int(a.unique_fmpz()),int(b.unique_fmpz()),opt,L,str(height)+"/100"
if __name__=='__main__':
 mode=int(sys.argv[1]);workers=int(sys.argv[2]);sel=set(map(int,sys.argv[3:]))
 jobs=[(k,h,mode) for k,h in hmat() if not sel or k in sel]
 if not sel:assert len(jobs)==11438
 with ProcessPoolExecutor(max_workers=workers) as pool:
  for x in pool.map(one,jobs):print(*x,flush=True)
