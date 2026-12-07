"""Refit the same compressed points with predeclared bin deletion and ruler choices."""
import numpy as np
from scipy.optimize import minimize
from fit import shapes,z,ix,kinds,y,c
C=np.loadtxt('cov.txt')
def check(mode, beta, keep):
  V=np.linalg.inv(C[np.ix_(keep,keep)]); data=y[keep]
  def f(t, details=False):
    m,n=t[:2]; b=t[-1] if beta is None else beta
    dm,dh=shapes(m,n,mode,b)
    u=np.where(kinds=='DM_over_rs',dm[ix],np.where(kinds=='DH_over_rs',dh[ix],(z*dm[ix]**2*dh[ix])**(1/3)))[keep]
    a=(u@V@data)/(u@V@u)
    r=u*a-data
    chi=r@V@r
    if details:return [*t,c/a,chi]
    return chi
  x=[(.01,.99),(-3,3)]
  if beta is None:x+= [(-1,2)]
  guesses=[[.35,-.2],[.47,-.74],[.65,-1.1]]
  o=min((minimize(f,s+([1] if beta is None else []),bounds=x,method='L-BFGS-B',options={'ftol':1e-12}) for s in guesses),key=lambda r:r.fun)
  return f(o.x,True)
for mode in ['I','II']:
  for name,keep in [('all',z>0),('omit-LyA',z<2.33),('omit-LRG2',z!=.706)]:
    for beta in (None,1,0):
      print(mode,name,beta,check(mode,beta,keep),flush=True)
