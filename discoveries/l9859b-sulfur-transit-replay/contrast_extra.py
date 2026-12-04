import numpy as np, glob
from scipy.stats import chi2
x,p=np.load('tpl.npz')['2'].T
def estimate(t,m,B,w,trim,poly,block,clip,template=True,first=640):
 cut=(abs(t)<=trim) & (np.arange(len(t))>=first)
 med=np.nanmedian(B[:,abs(t)>.57],axis=1)
 Z=B/med[:,None]
 white=np.nanmedian(Z,axis=0)
 # Chromatic curve with common-mode divide, retain only simultaneous valid contrasts.
 if template:
  q=np.trapezoid(np.interp(w[:,None]+np.linspace(-.02,.02,501),x,p),dx=1/500,axis=1)
 else:
  q=((w>4.20)&(w<4.37)).astype(float)*20
 # Robust white adjacent differences, out-of-transit only.
 oot=np.abs(t)>.57
 std=1.4826*np.nanmedian(abs(np.diff((Z/white).T,axis=0)[oot[:-1]&oot[1:]]),axis=0)/2**.5
 z=Z/white if clip else Z
 complete=np.all(np.isfinite(z),axis=0)
 q=q-np.average(q,weights=1/std**2)
 coef=q/std**2/(q*q/std**2).sum()
 y=1e6*coef@z[:,complete]
 t,m,cut=(s[complete] for s in (t,m,cut))
 t,m,y=(s[cut] for s in (t,m,y))
 U=np.stack([t**k for k in range(poly+1)],axis=1)
 X=np.hstack([U,-m[:,None]])
 for _ in range(3):
  b=np.linalg.lstsq(X,y,rcond=None)[0]
  resid=y-X@b
  keep=np.abs(resid)<6*1.4826*np.median(abs(resid-np.median(resid)))
  X,y,t=(s[keep] for s in (X,y,t))
 b=np.linalg.lstsq(X,y,rcond=None)[0]; err=y-X@b
 xt=np.linalg.pinv(X)[-1]
 ov=xt*err
 blocknum=np.floor(t*60/block).astype(int)
 se=np.sum(np.bincount(blocknum-blocknum.min(),weights=ov)**2)**.5
 nw=(ov@ov+sum(2*(1-k/(block+1))*(ov[:-k]@ov[k:]) for k in range(1,block+1)))**.5
 iid=np.sum(ov**2)**.5
 return b[-1],se,nw,iid,len(y),np.sqrt(np.mean(np.power(err,2)))
def summarize(a,s):
 a,s=np.array(a),np.array(s); h=(1/s**2).sum(); sy=(a/s**2).sum()
 return [sy/h,1/h**.5,sy/h**.5]
def one(poly,trim,block,clip,first):
 R=[]
 for f in sorted(glob.glob('v?.fits.curves.npz')):
  D=np.load(f)
  R.append([estimate(*[D[k+str(d)] for k in 'tmbw'],trim,poly,block,clip,first=first) for d in range(2)])
 # independence of detectors is conditional; show individual detectors and visits
 A=np.array(R)
 for ii,ss in [(0,1),(0,3)]:
  print('settings',poly,trim,block,clip,first,'col',ss,'visit/det',np.round(A[:,:,[ii,ss]],3).tolist())
  print('pooled',np.round(summarize(A[:,:,ii],A[:,:,ss]),3), 'LOOs',[np.round(summarize(np.delete(A[:,:,ii],i,0),np.delete(A[:,:,ss],i,0)),3).tolist() for i in range(len(R))])
if __name__=='__main__':
 for poly in (1,2,3,4,5,6):
  for first in (100,640):
   one(poly,3,5,True,first)
