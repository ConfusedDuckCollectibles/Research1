import numpy as np
from scipy.integrate import trapezoid
from scipy.special import ive,logsumexp
from scan import grid,ivlog
def mass_above_zero(areas,knweights):
 r=np.linspace(0,55,2201)
 s=np.sqrt(areas)
 logp=knweights-logsumexp(knweights)-ivlog(areas)
 logpdf=[]
 for rr in np.array_split(r,12):
  u=s[:,None]*rr[None,:]
  us=np.maximum(u,1e-10)
  q=ive(1,us)/us
  logf=np.log(q)+u-.5*rr**2
  logpdf.extend(logsumexp(logp[:,None]+logf,axis=0))
 logpdf=np.array(logpdf)
 # ivlog includes the same normalization constant for every row.
 pdf=np.exp(logpdf-np.max(logpdf));pdf/=trapezoid(pdf,r)
 above=trapezoid(np.where(pdf>pdf[0],pdf,0),r)
 keep=r[pdf>pdf[0]]
 mean=trapezoid(pdf*r,r)
 return above,mean,(float(keep[0]),float(keep[-1])) if len(keep) else None
for broad in (False,True):
 z,w=grid(6,broad)
 for k in ['012','021']:
  j=1 if k=='012' else 2
  acc,mass,v=mass_above_zero(z[k][:,j],w+ivlog(z[k]).sum(axis=1))
  print('computed fraction above density at zero',broad,k,acc,'mean',mass,'range',v,flush=True)
