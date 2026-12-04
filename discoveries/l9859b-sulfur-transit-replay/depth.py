import numpy as np,sys,warnings
from scipy.ndimage import median_filter
from scipy.stats import chi2
from raw import run
warnings.filterwarnings('ignore',message='All-NaN slice encountered')
t0=np.array([60339.398562,60343.904827,60346.157945,60359.676755])
inc=np.array([[88.76,89.27],[87.20,87.97],[88.08,89.27],[88.83,88.60]])
ar=np.array([[16.73,17.34],[13.51,15.16],[15.43,17.47],[16.91,16.34]])
x,p=np.load('tpl.npz')['2'].T
def bin_all(A,j,d):
 entries=[a for a in A if ((np.nanmedian(a['WAVELENGTH'])>3.8)==bool(d))]
 D={k:np.concatenate([a[k] for a in entries]) for k in A[0]}
 t=(D['TDB-MID']-t0[j])*24
 ph=2*np.pi*t/(24*2.2531138)
 r=ar[j,d]*np.hypot(np.sin(ph),np.cos(ph)*np.cos(np.deg2rad(inc[j,d])))
 # approximate small-planet chord-crossing, full at separation below .975
 zz=(r-1)/.025
 g=(np.arccos(np.clip(zz,-1,1))-np.clip(zz,-1,1)*np.sqrt(np.maximum(1-zz**2,0)))/np.pi
 mu=np.sqrt(np.maximum(1-r*r,0))
 M=g*(1-.15*(1-mu)-.25*(1-mu)**2)/(1-.15/3-.25/6)
 lam0=np.nanmedian(D['WAVELENGTH'],axis=0)
 F=D['FLUX'].copy()
 # Ignore DO_NOT_USE and nonfinite values, not DQ bits like reference flags.
 F[(D['DQ']&1)!=0]=np.nan
 v=abs(t)>.57
 F0=np.nanmedian(F[v],axis=0)
 F[:,~(F0>0)]=np.nan
 F=F/F0
 ok=np.nanmedian(np.abs(F-1),axis=0)<.02
 step=.04
 ww=np.arange(2.89,3.71,.04) if not d else np.arange(3.85,5.15,.04)
 B=np.array([np.nanmean(np.where(abs(F[:,k]-1)<.04,F[:,k],np.nan),axis=1) for w in ww for k in [ok&(abs(lam0-w)<step/2)]])
 return t,M,B,ww
def regress(t,M,B,ww,trim,poly):
 vals=[]
 for w,y in zip(ww,B):
  idx=(abs(t)<trim)&np.isfinite(y)
  assert idx.sum()>100
  k=t[idx]; g=M[idx]; yy=y[idx]
  X=np.array([k**i for i in range(poly+1)]+[-g]).T
  # Clip only after extracting a baseline + transit. Fit errors from empirical residuals.
  for _ in range(3):
   a=np.linalg.lstsq(X,yy,rcond=None)[0]
   nz=(yy-X@a); keep=abs(nz-np.median(nz))<5*1.4826*np.median(abs(nz-np.median(nz)))
   X,yy=X[keep],yy[keep]
  a=np.linalg.lstsq(X,yy,rcond=None)[0]
  res=yy-X@a
  s2=res@res/(len(yy)-len(a))
  sig=1e6*np.sqrt(s2*np.linalg.inv(X.T@X)[-1,-1])
  vals.append([w,a[-1]*1e6,sig])
 return np.array(vals)
def report(W):
 w,y,s=W.T
 q=np.interp(w[:,None]+np.linspace(-.02,.02,99),x,p).mean(axis=1)
 U=np.array([(w<3.8)*1.,(w>3.8)*1.]).T
 res=lambda x:x/s-U/s[:,None]@np.linalg.lstsq(U/s[:,None],x/s,rcond=None)[0]
 v,u=res(y),res(q)
 return np.array([u@v/(u@u),1/np.linalg.norm(u),u@v/np.linalg.norm(u),v@v]),(u@v,u@u)
if __name__=='__main__':
 for path in sys.argv[1:]:
  j=int(path[1])-1
  A=run(path)
  inputs=[bin_all(A,j,d) for d in range(2)]
  np.savez(path+'.curves.npz',**{f'{k}{j}':a for j,b in enumerate(inputs) for k,a in zip('tmbw',b)})
  for trim in [1.2,1.35,1.5,1.65,1.9]:
   for poly in [1,2,3]:
    vals=np.vstack([regress(*inp,trim,poly) for inp in inputs])
    res,stats=report(vals)
    print(j+1,trim,poly,np.round(res,4),stats,flush=True)
    np.save(f'{path}-{trim}-{poly}.npy',vals)
