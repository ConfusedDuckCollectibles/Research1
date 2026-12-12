import math, os
import fitz,numpy as np
from scipy.special import roots_legendre
from scipy.optimize import minimize_scalar
from scipy.linalg import cho_factor,cho_solve
from scipy.interpolate import CubicSpline
C_LIGHT=299792.458
def line_json(p,f):
  vel= [u for u in p.get_drawings() if u["width"] and u['width']>2.5 and u['color'] and .74<u['color'][2]<.77][1]
  zz=np.array([u[1].x for u in vel['items']]+[vel['items'][-1][2].x])
  py=np.array([u[1].y for u in vel['items']]+[vel['items'][-1][2].y])
  yy,scale=(288.199,8000/(288.199-196.500)) if f.startswith('GP') else (325.199,6000/(325.199-196.500))
  return CubicSpline((zz-zz[0])*2.5/(zz[-1]-zz[0]),(yy-py)*scale,bc_type='natural')
P=np.genfromtxt('pantheon.dat',names=True,usecols=(2,4,6,8,13,26,27))
z0=P['zCMB']; n=len(P)
v0=np.loadtxt('pantheon.cov').ravel()
assert v0[0]==n
V=v0[1:].reshape(n,n)
x,wt=roots_legendre(32)
def mu(z,hel,observed,om): # z is scale-factor redshift, observed is CMB-frame redshift
 q=z[:,None]*(1+x[None,:])*.5
 area= z*.5*np.sum(wt[None,:]/np.sqrt(1+om*((1+q)**3-1)),axis=1)
 return 5*np.log10((1+hel)*(1+observed)/(1+z)*area)
d2=np.pi/180
for name in ['GP_tot.pdf','Bezier_tot.pdf']:
 with fitz.open(name) as doc: v=line_json(doc[0],name)
 print(name)
 for lo in (.025,.05,.1):
  for kind in ('CMB','HD'):
   chosen=(z0>lo)&(z0<2.26)&(P['IS_CALIBRATOR']==0)
   pp=P[chosen]
   obs=pp['z'+kind]
   hel=pp['zHEL']
   radec=pp['RA']*d2,pp['DEC']*d2
   dirs=np.array([np.cos(radec[0])*np.cos(radec[1]),np.sin(radec[0])*np.cos(radec[1]),np.sin(radec[1])]).T
   cov=V[chosen,:][:,chosen]
   cv=cho_factor(cov)
   # Nuisance approximates smooth angle dipole at low z; freeze at Planck distance response.
   Er=np.sqrt(1+.3153*((1+obs)**3-1))
   area=10**(mu(obs,hel,obs,.3153)/5)/(1+hel)
   amp=-5/np.log(10)/C_LIGHT*((1+obs)/(Er*area)-1)
   X=np.column_stack([np.ones(len(obs)),dirs*amp[:,None]])
   invX=cho_solve(cv,X); gram=X.T@invX
   def chisq(om,A):
    # Independent root solution, proper relativistic longitudinal Doppler formula
    z=obs.copy()
    for _ in range(18):
      beta=A*v(z)/C_LIGHT
      z=(1+obs)*np.sqrt((1-beta)/(1+beta))-1
    err=np.max(abs((1+z)*np.sqrt((1+A*v(z)/C_LIGHT)/(1-A*v(z)/C_LIGHT))-1-obs))
    assert err<1e-10
    y=pp['m_b_corr']-mu(z,hel,obs,om)
    y=y-X@np.linalg.solve(gram,invX.T@y)
    return y@cho_solve(cv,y)
   def profile(A):
    p=minimize_scalar(lambda O: chisq(O,A),bounds=(.10,.75),method='bounded',options={'xatol':2e-6})
    return p.fun,p.x
   null,omn=profile(0); one,om1=profile(1)
   bf=minimize_scalar(lambda A:profile(A)[0],bounds=(-.6,1.3),method='bounded',options={'xatol':1e-4})
   sig=.01/np.sqrt((profile(bf.x+.01)[0]+profile(bf.x-.01)[0]-2*bf.fun)/2)
   print(f'{lo:.3f} {kind:3} n{len(obs)} null={null:.5f} Om0={omn:.5f} Om1={om1:.5f} dchi2_solid={one-null:.5f} best={bf.x:.5f}+/-{sig:.5f} dchi2_free={bf.fun-null:.5f}',flush=True)
