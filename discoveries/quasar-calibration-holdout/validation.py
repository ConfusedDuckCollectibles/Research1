"""Flux-space high-redshift validation. Prediction uses no hold-out X-ray outcomes."""
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import norm
from catalog import dist,load_all

def fit_predict(a,H0=.70,om=.30,alpha=True,split=1.965,group=False):
    z,u,du,fx,df,g0=a.T
    H0*=100
    d=dist(z,H0,om)
    base=np.log10(4*np.pi)+2*np.log10(d)
    xx=u+base
    xx-=np.mean(xx[z<=split])
    zz=np.log10(1+z)
    ii=z<=split
    # Restrict group-intercept checks to surveys represented in training.
    if group:
        keep=np.isin(g0,np.unique(g0[ii]));ii=ii&keep
    else:keep=np.ones(len(z),bool)
    gs=np.unique(g0[ii])
    cols=[np.ones(len(z)),xx]
    if alpha:cols.append(zz)
    if group:cols.extend((g0==g).astype(float) for g in gs[1:])
    X=np.vstack(cols).T
    y=fx+base
    gamma=.6
    def profile(logsig):
        D=df**2+(gamma*du)**2+np.exp(2*logsig)
        x=X[ii];w=1/D[ii]
        inv=np.linalg.inv(x.T@(w[:,None]*x))
        p=inv@(x.T@(w*y[ii]))
        r=y-X@p
        return (.5*np.sum(np.log(D[ii])+r[ii]**2/D[ii]),p,D,r,inv)
    for _ in range(5):
        s=minimize_scalar(lambda v:profile(v)[0],bounds=(-4,-.8),method='bounded').x
        _,pp,D,r,C=profile(s);gamma=pp[1]
    res=[]
    for lo,hi in [(split,2.5),(2.5,3.5),(3.5,8),(split,8)]:
       ix=(z>lo)&(z<=hi)&keep
       w=1/D[ix];den=w.sum()
       B=X[ix].T@w/den
       m=w@r[ix]/den
       se=(1/den+B@C@B)**.5
       res.append((int(ix.sum()),round(m,4),round(se,4),round(m/se,3)))
    return int(ii.sum()),round(np.exp(s),5),np.round(pp,5),res
if __name__=='__main__':
 import sys
 a=load_all(sys.argv[1])
 for h,m in [(.674,.315),(.7,.30),(.73,.30),(.7,.25),(.7,.40)]:
  for group in (False,True):
   for ev in (True,False):
    print(h,m,group,ev,fit_predict(a,h,m,ev,group=group),flush=True)
