from pathlib import Path
from scipy.spatial import cKDTree
import numpy as np
from datetime import datetime
from catalog import load
M=Path('catalog-manifest.txt').read_text().splitlines()
assert len(M)==len(set(M))
xs=[f+'.npz' for f in M if f.startswith('r0105501')];ys=[f+'.npz' for f in M if f.startswith('r0105502')]
X=[load(f)for f in xs];Y=[load(f)for f in ys]
def contrast(a,b,rad=.15,iso=1.5,snr=30):
 ix=np.flatnonzero(a['isol']>iso);d,j=b['tree'].query(a['xy'][ix]);dd,ii=a['tree'].query(b['xy'][j])
 keep=(d<rad)&(ix==ii)&(b['isol'][j]>iso)
 for z,h in [(a,ix),(b,j)]:
  keep&=((z['image_flags'][h]&3)==0)&(z['psf_flags'][h]==0)&(z['psf_flux'][h]>0)&(z['aper04_flux'][h]>0)&(z['aper08_flux'][h]>0)&np.isfinite(z['fwhm'][h])&(z['psf_flux_err'][h]>0)&(z['psf_flux'][h]>snr*z['psf_flux_err'][h])
 i=ix[keep]; j=j[keep]
 if len(i)<50:return None
 ratios=[b[f][j]/a[f][i] for f in ['fwhm','aper04_flux','aper08_flux','psf_flux']]
 R=np.c_[*ratios,ratios[3]/ratios[1],ratios[3]/ratios[2]]
 out=np.r_[len(i),np.median(R,axis=0)]
 center=np.array([250.42*np.cos(np.deg2rad(36.45)),36.45])*3600
 quadrant=2*(a['xy'][i,0]>center[0])+(a['xy'][i,1]>center[1])
 return out,[np.median(R[quadrant==k,-2]) if np.sum(quadrant==k)>=30 else np.nan for k in range(4)]
def summary(label,pairs,**kw):
 z=[v for x,y in pairs if (v:=contrast(x,y,**kw))]
 ar=np.array([v[0] for v in z]);q=np.asarray([v[1]for v in z]); print(label,len(z))
 print('  columns: N pair, FWHM, a04, a08, PSF, PSF/a04, PSF/a08; 5/50/95% pair quantiles')
 for row in np.quantile(ar,[.05,.5,.95],axis=0): print(' '.join(f'{x:.6f}' for x in row))
 print('  quadrant median PSF/a04',np.nanmedian(q,axis=0))
 if label=='November only':
  print('  log width vs log PSF/a04 correlation',np.corrcoef(np.log(ar[:,[1,5]]).T)[0,1])
 return ar
import itertools
print('Frames',len(X),len(Y))
ar=summary('Cross epochs',itertools.product(X,Y));assert np.max(ar[:,5])<.96
summary('Cross strict',itertools.product(X,Y),rad=.10,iso=1.,snr=50)
summary('October only',itertools.combinations(X,2));summary('November only',itertools.combinations(Y,2))
