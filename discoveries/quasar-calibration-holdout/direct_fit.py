"""Independent flux-space check: simultaneous optimization and dense prediction."""
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import cho_factor,cho_solve
from catalog import dist,load_all

def check(data,H0,Om,evolve,groups=False,sys_dex=0,train_floor=0,train_ceiling=1.965):
 z,u,du,y,dy,g=data.T
 take=(z<=train_ceiling)&(z>=train_floor)
 use=np.isin(g,np.unique(g[take])) if groups else np.ones(len(z),bool)
 ho=(z>train_ceiling)&use
 LL=np.log10(4*np.pi)+2*np.log10(dist(z,H0,Om))
 dep=y+LL
 X=[np.ones(len(z)),u+LL-np.mean((u+LL)[take])]
 if evolve:X.append(np.log10(1+z))
 if groups:X.extend((g==code).astype(float) for code in np.unique(g[take])[1:])
 X=np.array(X).T
 def fit(v):
  p=v[:-1];s=np.exp(2*v[-1])
  R=dep-X@p
  D=dy**2+p[1]**2*du**2+s
  D0=D[take];R0=R[take];X0=X[take]
  score=.5*np.sum(np.log(D0)+R0**2/D0)
  jac=np.r_[-X0.T@(R0/D0), (1-(R0**2/D0))@(s/D0)]
  jac[1]+=(1-(R0**2/D0))@(p[1]*du[take]**2/D0)
  return score,jac
 init=np.r_[np.mean(dep[take]),.6,np.zeros(X.shape[1]-2),-1.5]
 result=minimize(fit,init,method='BFGS',jac=True,options={'gtol':1e-7})
 assert np.max(abs(fit(result.x)[1]))<.01
 v=result.x;p=v[:-1]
 R=dep-X@p; D=dy**2+p[1]**2*du**2+np.exp(2*v[-1])
 covariance=np.linalg.inv((X[take].T/D[take])@X[take])
 E=np.diag(D[ho])+X[ho]@covariance@X[ho].T
 if sys_dex:E+=sys_dex**2*(g[ho,None]==g[None,ho])
 rr=R[ho]; W=1/D[ho];W/=W.sum()
 cf=cho_factor(E)
 zscore=(W@rr)/np.sqrt(W@E@W)
 loss=.5*(rr@cho_solve(cf,rr)+2*np.log(np.diag(cf[0])).sum())
 return int(ho.sum()),float(W@rr),float(zscore),float(loss)
if __name__=='__main__':
 import sys
 a=load_all(sys.argv[1])
 for mode in (False,True):
  for sig,floor,cut in [(0,0,1.965),(.02,0,1.965),(.05,0,1.965),(.1,0,1.965),(0,.7,1.965),(0,0,1.94),(0,0,1.99)]:
   s=check(a,70,.3,False,mode,sig,floor,cut);e=check(a,70,.3,True,mode,sig,floor,cut)
   print(f'groups={mode}, drift={sig}, z_floor={floor}, cut={cut}: standard {s}; evolving {e}; heldout improvement in -2logL {2*(s[-1]-e[-1]):.3f}')
