import math, numpy as np
from depth import t0, ar, inc
from contrast_extra import estimate,summarize
def shape(t,j,d,L=.31623,Q=0):
 # Approximate Eureka! common fitted geometry (Table A1 arithmetic proxy), per-visit mid-point.
 r=np.mean(ar)*np.hypot(np.sin(2*np.pi*t/(24*2.2531138)),np.cos(2*np.pi*t/(24*2.2531138))*np.cos(np.deg2rad(inc.mean())))
 z=np.clip((r-1)/.025,-1,1); mu=np.sqrt(np.maximum(1-r*r,0))
 return (np.arccos(z)-z*np.sqrt(1-z*z))/np.pi*(1-L*(1-mu)-Q*(1-mu)**2)/(1-L/3-Q/6)
for geometry in ['individual','unified']:
 for nrs1_pol in (1,2):
  for block in (1,2,5,10):
   rr=[]
   for j in range(4):
    d0=np.load(f'v{j+1}.fits.curves.npz')
    cc=[]
    for d in (0,1):
      t,m,B,w=[d0[k+str(d)] for k in 'tmbw']
      if geometry=='unified': m=shape(t,j,d)
      first=640 if d==1 and j in (1,3) else 0
      cc.append(estimate(t,m,B,w,3,nrs1_pol if d==0 else 1,block,True,first=first)[:2])
    rr.append(cc)
   a,s=np.array(rr).transpose(2,0,1)
   print(geometry,nrs1_pol,block,'each',np.round([(summarize(x,y)[0],summarize(x,y)[1]) for x,y in zip(a,s)],3).tolist(), 'pool',np.round(summarize(a,s),3),'no v2',np.round(summarize(np.delete(a,1,0),np.delete(s,1,0)),3))
