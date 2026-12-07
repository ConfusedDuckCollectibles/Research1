"""Paired trend and change-point audit of released Greenland plotting data."""
from pathlib import Path
import numpy as np
import h5py,openpyxl
from scipy.stats import rankdata,linregress
from itertools import product
rng=np.random.default_rng(12701)
pts=[]
for fn in ['1.nc','fig3_data_wwe.nc','fig3_data_wde.nc']:
 with h5py.File(Path('main_data')/fn,'r') as f:
  y=f['year'][:]
  print(fn,len(y),y.min(),y.max())
  assert np.array_equal(y,np.arange(1979,2024))
  if 'fig3' in fn:pts.append({k:f[k][:] for k in ['WWE','WDE']})
s=openpyxl.load_workbook(next(Path('main_data').glob('4_*.xlsx')),data_only=True).active
A=np.array([list(map(float,r[:5])) for r in list(s.values)[1:]],float)
assert np.array_equal(A[:,0],y)
W=A[:,1]+A[:,2];D=A[:,3];SMB=A[:,4]
for f in pts:
 assert np.max(abs(f['WWE']-W))<1e-6
 assert np.max(abs(f['WDE']-D))<1e-6
n=len(y);t=y-y.mean();S=t@t
def slope(a): return t@a/S
smb=slope(SMB);event=slope(W+D);res=smb-event
print('observed, event-removed, diagnosed fraction:',smb,res,event/smb)
print('WWE and WDE slopes',slope(W),slope(D))
for obs,e,k in ((SMB,W+D,'joint'),(SMB,W,'wet'),(SMB,D,'dry')):
 a1=obs-obs.mean()-t*slope(obs);a2=e-e.mean()-t*slope(e)
 Q=np.stack((a1,a2),axis=1)
 ratio=[]
 for block in [1,3,5,7]:
  ix=rng.integers(0,n,(20000,int(np.ceil(n/block))))
  idx=(ix[:,:,None]+np.arange(block)[None,None,:]).reshape(len(ix),-1)[:,:n]%n
  slopes=np.einsum('sni,n->si',Q[idx],t)/S+np.array([slope(obs),slope(e)])
  keep=slopes[:,0]<0
  ci=np.quantile(slopes[keep,1]/slopes[keep,0],[.025,.5,.975])
  print(k,'block',block,'fraction percentile',np.round(ci,4),'nonneg denominator',int((~keep).sum()))
def pettitt(a):
 n=len(a);T=(2*rankdata(a)-n-1).cumsum();k=int(np.argmax(abs(T)))
 return k,abs(T[k]),min(1,2*np.exp(-6*T[k]**2/(n**3+n**2)))
# Add a level break to a common linear trend, scan only interior splits.
# The trend is removed from both the response and every candidate step.
X=np.stack([np.ones(n),t],axis=1);G=X@np.linalg.pinv(X)
K=np.arange(8,n-8+1)
Z=(np.arange(n)[None,:]>=K[:,None]).astype(float)
R=Z-Z@G
R=R/np.linalg.norm(R,axis=1)[:,None]
for label,a in [('WWE',W),('WDE',D)]:
 k,u,p=pettitt(a); kd,ud,pd=pettitt(a-G@a)
 print(label,'Pettitt last pre,first post,U,p',int(y[k]),int(y[k]+1),u,p)
 print(label,'detrended Pettitt conventional descriptive',int(y[kd]),ud,pd)
 D0=a-G@a
 Z0=(R@D0)**2
 k0=int(np.argmax(Z0))
 stat=lambda vs: np.max((vs@R.T)**2,axis=1)/(np.sum(vs*vs,axis=1)-np.max((vs@R.T)**2,axis=1))*(n-3)
 test=float(stat(D0[None,:])[0])
 print(label,'largest level step after prefit linear, first post:',y[K[k0]],'max F',test)
 for block in [1,3,5,7]:
  sign=rng.choice([-1,1],(25000,int(np.ceil((n+block-1)/block))))
  offset=rng.integers(0,block,len(sign))
  ii=(np.arange(n)[None,:]+offset[:,None])//block
  B=sign[np.arange(len(sign))[:,None],ii]*D0
  B=B-B@G
  p=(1+sum(stat(B)>=test))/(1+len(B))
  print(label,'trend plus searched step; Rademacher block',block,'p',round(p,4))
# Sensitivity of trend ratio to 2024, a not-observed row, not imputation.
end=np.arange(1979,2025);tt=end-end.mean()
def implied2024(target,total):
 return (target*(tt[:-1]@SMB+tt[-1]*total)-tt[:-1]@(W+D))/tt[-1]
for total in [-200,-100,0,100]:
 print('hypothetical 2024 total',total,'event need for .5',implied2024(.5,total))
