from PIL import Image
import numpy as np
from scipy.interpolate import PchipInterpolator
def trace(fn):
 img=Image.open(fn).convert('RGB')
 img.thumbnail((1050,700),Image.Resampling.LANCZOS)
 rgb=np.asarray(img,dtype=int)
 y1,y2=(440.5,210.5) if '1938' in fn else (444.5,244.5)
 out=[]
 ix=np.arange(130,994)
 for c in ((255,127,14),(31,119,180),(44,160,44)):
  d=((rgb[:,ix,:]-c)**2).sum(axis=2)
  d[:50]=100000;d[515:]=100000
  vals=[]
  for j,x in enumerate(ix):
   rr=np.flatnonzero(d[:,j]<2400)
   if len(rr):
    high=rr[-1]
    if x<580 or high>322:
     vals.append((x,rr[rr>high-4].mean()))
  x,y=np.array(vals).T; mass=7+(x-129.5)/144
  y=1+(y1-y)/(y1-y2)
  k=(mass>7.02)&(mass<12.98)
  out.append(PchipInterpolator(mass[k][::7],y[k][::7]))
 return out
if __name__=='__main__':
 for s in ['cm_B1938_A.png','cm_J0946_H_z0.222.png']:
  fs=trace(s)
  for m in np.arange(7,13.1,.5):print(s,round(m,3),*[round(float(f(m)),4) for f in fs])
