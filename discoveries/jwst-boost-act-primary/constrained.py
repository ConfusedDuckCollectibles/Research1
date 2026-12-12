"""Optional ACT-linked calibrations and illustrative Gaussian TT residual widths."""
from scipy.optimize import least_squares
from independent import C, S, cuts, y, shell, z
import numpy as np
L=np.linalg.cholesky(C)
from scipy.linalg import solve_triangular
def white(x):return solve_triangular(L,x,lower=True)
tags=np.concatenate([np.full(len(x[1]),j) for j,x in enumerate(cuts)])
data=white(y)
def profile(m,sigma,ksz_template=S):
  def F(p):
   a,b=p[:2]
   coef=np.exp(a+b*tags)
   c=0 if len(p)==2 else p[2]
   resid=data-white(coef*m+c*ksz_template)
   if sigma>0 and np.isfinite(sigma):resid=np.r_[resid,c/sigma]
   return resid
  f=least_squares(F,np.zeros(3 if sigma else 2),xtol=1e-12,ftol=1e-12,gtol=1e-12)
  assert f.success
  return np.dot(f.fun,f.fun),f.x
for sig in [0,.5,1,2,4,float('inf')]:
 b,bp=profile(shell(z["base"]),sig)
 for key in ["all_k30_b1.15","z6to15k01_k30_b1.15"]:
  v,vp=profile(shell(z[key]),sig)
  print('sigma',sig,key,'contrast',v-b,'base',bp,'boost',vp)
