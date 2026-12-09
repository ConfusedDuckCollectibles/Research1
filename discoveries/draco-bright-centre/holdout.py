"""Predefined central holdouts and three smooth background-plus-tracer models."""
import numpy as np
from scipy.stats import binomtest
from scipy.optimize import minimize
from numpy.polynomial.legendre import leggauss
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
 from central import x,xy,qual,t,G,center
gx,gw=leggauss(64)
def integral(fn,lo,hi):
 r=(hi-lo)*(gx+1)/2+lo
 return np.sum(gw*r*fn(r))*(hi-lo)/2
def fit(r,fun,lo,hi):
 held=np.sum(r<lo)
 raw=r[(r>=lo)&(r<hi)]
 def obj(x):
  s,b=np.exp(x)
  fn=lambda r:fun(r/s)+b
  return -np.sum(np.log(fn(raw)))+len(raw)*np.log(integral(fn,lo,hi))
 p=minimize(obj,np.log([8,.02]),method='L-BFGS-B',bounds=[(np.log(1),np.log(50)),(-12,1)])
 assert p.success
 s,b=np.exp(p.x)
 f=lambda r:fun(r/s)+b
 io,ii=[integral(f,*u) for u in ((lo,hi),(0,lo))]
 exact=binomtest(held, held+len(raw), ii/(ii+io))
 return held,len(raw)*ii/io,exact.pvalue,s,b
models={'Plummer':lambda x:(1+x*x)**-2,'exponential':lambda x:np.exp(-x),'Gaussian':lambda x:np.exp(-x*x)}
def rp(c,ell=False):
 xx,yy=xy(x,c).T
 theta=np.deg2rad(92.47)
 if ell:
  xx,yy=xx*np.sin(theta)+yy*np.cos(theta),(xx*np.cos(theta)-yy*np.sin(theta))/.734
 return np.hypot(xx,yy)
for cc in [center,(260.0517,57.9153)]:
 for elliptical in [False,True]:
  r=rp(cc,elliptical)[qual&t]
  for cut in (1,2,3,4):
   print(cc,elliptical,cut,{name:tuple(round(a,4) for a in fit(r,fn,cut,36)) for name,fn in models.items()})
