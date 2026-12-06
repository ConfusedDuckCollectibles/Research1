import numpy as np
from scipy.stats import norm
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import least_squares
import ast
# Reuse only independent published input plus the reconstructed vector table.
mod=ast.parse(open('fitsets.py').read())
parts=[]
for node in mod.body:
    ids=[getattr(v,'id',None) for v in getattr(node,'targets',[])]
    if isinstance(node,ast.FunctionDef) and node.name=='orbital' or any(x in ('sp','dates','image') for x in ids):parts.append(node)
exec(compile(ast.Module(body=parts,type_ignores=[]),'fitsets.py','exec'))
f=np.load('imagefits.npz')
def fit(A,q,jitter,annual,clip=None,groupsize=.30):
    if clip is not None:A=A[abs(A[:,5])<clip]
    _,ts,eu,nu,s,_,y=A.T
    u=np.c_[eu,nu];d=ts-2017.5
    groups=np.cumsum(np.r_[True,np.diff(ts)*365.25*24>groupsize])
    D=np.c_[u,u*d[:,None]]
    if annual:D=np.c_[D,u*np.cos(2*np.pi*d[:,None]),u*np.sin(2*np.pi*d[:,None])]
    # Allow variance decomposition from independent CCD to fully common transit jitter.
    g=-np.einsum('ij,ij->i',u,orbital(q,ts))
    X=np.c_[D,g]
    M=np.zeros((len(groups),X.shape[1],X.shape[1]))
    b=np.zeros_like(X)
    c=np.zeros_like(y);Xw=np.zeros_like(X)
    for k in np.unique(groups):
      a=np.flatnonzero(groups==k)
      V=np.diag(s[a]**2+max(0,.1**2-jitter**2))+jitter**2
      LL=np.linalg.cholesky(V)
      Xw[a]=np.linalg.solve(LL,X[a]);c[a]=np.linalg.solve(LL,y[a])
      M[a[0]]=Xw[a].T@Xw[a]; b[a[0]]=Xw[a].T@c[a]
    T=M.sum(0);r=b.sum(0)
    beta=np.linalg.solve(T,r); Z=np.linalg.inv(T)
    naive=np.linalg.lstsq(Xw,c,rcond=None)[0];assert np.max(abs(naive-beta))<1e-10
    er=c-Xw@beta
    U=np.array([Xw[groups==k].T@er[groups==k] for k in np.unique(groups)])
    V=Z@U.T@U@Z
    robust=np.sqrt(V[-1,-1]*len(U)/(len(U)-1))
    leave=np.array([np.linalg.solve(T-m,r-v)[-1] for m,v in zip(M,b) if m[-1,-1]>0])
    res0=c-Xw[:,:-1]@np.linalg.solve(T[:-1,:-1],r[:-1])
    xp=Xw[:,-1]-Xw[:,:-1]@np.linalg.solve(T[:-1,:-1],T[:-1,-1])
    effects=np.bincount(groups,res0*xp)[1:];obs=effects.sum()
    rng=np.random.default_rng(256153)
    tails=0
    for i in range(20):tails+=np.count_nonzero((2*rng.integers(0,2,(2500,len(effects)))-1)@effects <= obs+1e-13)
    return beta[-1], robust,leave.min(),leave.max(),(tails+1)/50001, len(set(groups)),len(y)
for file in ('monotone-projections.tsv','complete-projections.tsv'):
 A=np.loadtxt(file)
 for name in ('Qc','Qe'):
  for jitter in (0,.1):
   for annual in (0,1):
    b=fit(A,f[name],jitter,annual)
    print(file,name,jitter,annual,np.round(b[:5],6),b[5:],flush=True)
   b=fit(A,f[name],jitter,True,.5)
   print('clip .5',file,name,jitter,np.round(b[:5],6),b[5:],flush=True)

# Nonoverlapping dates with the Gaia DR2 observing window, not an independent mission calibration.
A=np.loadtxt('complete-projections.tsv')
for name in ('Qc','Qe'):
 b=fit(A[A[:,1]>=2016.46],f[name],.1,True)
 print('after mid-June 2016',name,np.round(b[:5],6),b[5:],flush=True)
