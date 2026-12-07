"""Independent weighted fit and small-cone approximation check."""
import argparse
from pathlib import Path
import openpyxl
import numpy as np
from scipy.optimize import minimize_scalar,least_squares
from scipy.stats import multivariate_normal
from scipy.linalg import solve
p=argparse.ArgumentParser()
p.add_argument('--source',type=Path,default=Path('cui-source.xlsx'))
a=p.parse_args()
W=openpyxl.load_workbook(a.source,data_only=True,read_only=True)
r=np.asarray(sorted([(z[1],z[2],z[3],int(z[4]=='K')) for z in W['Fig2b'].values if isinstance(z[0],int) and z[1]>=2006]))
t,y,s,b=r.T
theta=np.deg2rad(17.21)
def chis(P,ret=False):
    phi=2*np.pi*(t-2000)/P
    A=np.column_stack([np.cos(phi),np.sin(phi),np.ones(len(t))])
    coef=np.linalg.lstsq(A/s[:,None],y/s,rcond=None)[0]
    err=(A@coef-y)/s
    return (err@err,coef) if ret else err@err
G=np.linspace(5,25,801)
i=int(np.argmin([chis(q) for q in G]))
pfit=minimize_scalar(chis,bounds=(G[i-1],G[i+1]),method='bounded')
print(f'sinusoid period and chi2: {pfit.x:.6f} {pfit.fun:.6f}')
def geo(p_):
    P,t0,eta,amp=p_
    angle=-2*np.pi*(t-t0)/P
    psi=np.deg2rad(amp)
    A=np.sin(theta)*np.cos(psi)+np.cos(theta)*np.sin(psi)*np.cos(angle)
    B=np.sin(psi)*np.sin(angle)
    return eta+np.rad2deg(np.arctan2(B,A))
pars=[least_squares(lambda x:(geo(x)-y)/s,[pfit.x,t0,288,1.2],
                    bounds=([5,1990,265,.05],[25,2040,310,4]),
                    ftol=1e-12,gtol=1e-12,xtol=1e-12)
      for t0 in (2001,2005,2008,2012,2015,2018,2022,2025)]
z=min(pars,key=lambda x:x.fun@x.fun)
print(f'cone period and chi2: {z.x[0]:.6f} {z.fun@z.fun:.6f}')
phase=np.linspace(0,2*np.pi,200001)
psi=np.deg2rad(1.25)
x=np.sin(theta)*np.cos(psi)
y_n=np.sin(psi)*np.sin(phase)
x_n=x+np.cos(theta)*np.sin(psi)*np.cos(phase)
actual=np.rad2deg(np.arctan2(y_n,x_n))
approx=np.rad2deg(y_n/x)
print(f'Published cone: max deviation from first-order sinusoid {max(abs(actual-approx)):.6f} degree')
# For one grid point, check conditioning explicitly with an independent
# multivariate normal logpdf and positive-definite linear solves.
d=abs(t[:,None]-t[None,:])
C=12**2+2*b[:,None]*b[None,:]+(np.floor(t)[:,None]==np.floor(t)[None,:])+np.diag(s*s+.7**2)
C+=2.8**2*np.exp(-d/4)+3.**2*np.exp(-d/10)*np.cos(2*np.pi*d/10)
yp=y-288
q=np.searchsorted(t,2016)
mu=C[q:,:q]@solve(C[:q,:q],yp[:q],assume_a='pos')
Sigma=C[q:,q:]-C[q:,:q]@solve(C[:q,:q],C[:q,q:],assume_a='pos')
first=multivariate_normal.logpdf(yp[q:],mean=mu,cov=Sigma)
second=multivariate_normal.logpdf(yp,cov=C)-multivariate_normal.logpdf(yp[:q],cov=C[:q,:q])
assert abs(first-second)<1e-9
print(f'Conditional density agrees via independent formula: {first:.8f}')
