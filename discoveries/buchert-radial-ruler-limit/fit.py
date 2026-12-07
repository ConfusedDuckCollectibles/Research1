"""Fixed DESI compressed likelihood; test two radial ruler definitions."""
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import minimize,minimize_scalar,brentq
from functools import partial
F=np.genfromtxt('mean.txt',dtype=None,encoding=None)
z=F['f0']; zuniq,ix=np.unique(z,return_inverse=True)
y=F['f1']; kinds=F['f2']; W=np.linalg.inv(np.loadtxt('cov.txt')); assert np.linalg.eigvalsh(W).min()>0
c=299792.458
def shapes(m,n,mode,beta,tol=2e-10):
 E=lambda a: np.sqrt(m*a**-3+(1-m)*a**n)
 if mode=='flat':
  a=1/(1+zuniq)
  return np.array([quad(lambda z:1/E(1/(1+z)),0,Z,epsabs=tol)[0] for Z in zuniq]),1/E(a)
 ks=1 if mode=='I' else (n+6)*(1-m)/4
 def geo(a,r):
  k=-ks*a**(n+2)
  X=1-k*r*r
  log_kp=-(n+2)*k*r*r/(2*a*X)
  return X,log_kp
 def rhs(Z,Y):
  a,r=Y
  X,lp=geo(a,r)
  daf=-a/(1+Z)/(1-a*lp)
  return [daf,-np.sqrt(X)/(a*a*E(a))*daf]
 sol=solve_ivp(rhs,(0,max(zuniq)),(1.,0.),t_eval=zuniq,rtol=tol,atol=tol*0.01)
 assert sol.success
 a,r=sol.y
 X,lp=geo(a,r)
 georad=1/(a*(1+zuniq)*(1-a*lp)*E(a))
 return r,georad*X**(0.5*beta)
def likelihood(m,n,mode,beta,tol=2e-10,meta=False):
 dm,dh=shapes(m,n,mode,beta,tol)
 unit=np.where(kinds=='DM_over_rs',dm[ix],np.where(kinds=='DH_over_rs',dh[ix],(z*dm[ix]**2*dh[ix])**(1/3)))
 amp=(unit@W@y)/(unit@W@unit)
 res=amp*unit-y
 if meta:return res@W@res,c/amp,res
 return res@W@res
def fit(mode,beta):
 if mode=='flat':
  opt=minimize_scalar(lambda m:likelihood(m,0,mode,beta),bounds=(.01,.99),method='bounded')
  m,n=opt.x,0
 else:
  opt=minimize(lambda x:likelihood(*x,mode,beta),[.4,-.7],method='L-BFGS-B',bounds=[(.01,.99),(-3,3)],options={'ftol':1e-13,'gtol':1e-6})
  m,n=opt.x
 test=likelihood(m,n,mode,beta,2e-12,True)
 def profile(x):
  if mode=='flat':return likelihood(x,0,mode,beta)
  return minimize_scalar(lambda q: likelihood(x,q,mode,beta),bounds=(-3,3),method='bounded').fun
 bracket=lambda q:profile(q)-test[0]-1
 lo=brentq(bracket,.0101,m) if bracket(.0101)>0 else .0101
 hi=brentq(bracket,m,.9899) if bracket(.9899)>0 else .9899
 print(mode,beta,'min',test[0],'Om',m,'profile68',lo,hi,'n',n,'alpha',test[1], 'res',test[2].round(4),flush=True)
 return test
if __name__=='__main__':
 for mode in ['flat','I','II']:
  for beta in ([0] if mode=='flat' else [1,.5,0]):fit(mode,beta)
 for m in [.3,.47]:
  dm,dh=shapes(m,-2,'II',0)
  a=1/(1+zuniq); E=lambda z:np.sqrt(m*(1+z)**3+(1-m)*(1+z)**2)
  dist=[np.sinh(np.sqrt(1-m)*quad(lambda u:1/E(u),0,z)[0])/np.sqrt(1-m) for z in zuniq]
  assert np.max(np.abs(dm-dist))<2e-8 and np.max(abs(dh-1/E(zuniq)))<2e-8
  _,bad=shapes(m,-2,'II',1)
  print('open FLRW at last z',zuniq[-1], 'coordinate/proper radial',bad[-1]/dh[-1],flush=True)
