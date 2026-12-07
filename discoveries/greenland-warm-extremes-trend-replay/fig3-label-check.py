from pathlib import Path
from scipy.stats import linregress
import h5py
import numpy as np
for key in ('wwe','wde'):
 with h5py.File(Path('main_data')/f'fig3_data_{key}.nc') as f:
  x,y=f['year'][:],f[key.upper()][:]
  j=int(f.attrs['cp_year'][0])
  s=np.array([float(f.attrs[k][0]) for k in ('beta1','beta2','delta_beta')])
  pre=x<j
  fit=np.array([linregress(x[v],y[v]).slope for v in (pre,~pre)])
  # Independent centered-dot and normal-equation slopes check the fit.
  for k,v in enumerate((pre,~pre)):
   t=x[v]-x[v].mean()
   assert np.isclose(fit[k],t@y[v]/(t@t))
   assert np.isclose(fit[k],np.linalg.lstsq(np.stack([np.ones_like(t),t],axis=1),y[v],rcond=None)[0][1])
  q=np.r_[fit,fit[1]-fit[0]]
  print(key,j,'annotation',s,'plotted fit',q)
  assert bool(np.allclose(s,q,atol=1e-8))==(key=='wwe')
  assert np.all(np.round(q,2)==np.array([-.29,-1.61,-1.32] if key=='wwe' else [-.11,-1.82,-1.71]))
