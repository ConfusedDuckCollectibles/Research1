from PIL import Image
from collections import Counter
import numpy as np
# Independent positions: linear spacing, smaller version, channel comparisons rather than nearest RGB.
a=np.asarray(Image.open('1-s2.0-S0923753426080701-gr2.jpg').convert('RGB'),dtype=float)
def cl(r,g,b):
 if r>190 and b<110:return 'P'
 if r>100 and g-r>25 and g-b>70:return 'S'
 if r<70 and g-r>30:return 'R'
 return 'N'
xs=108.9+4.1934*np.arange(154)
first=[cl(*np.median(a[276:280,round(x):round(x)+1],axis=(0,1))) for x in xs]
second=[cl(*np.median(a[300:304,round(x):round(x)+1],axis=(0,1))) for x in xs]
print('separate small raster paired table',Counter(zip(first,second)))
expect={('R','R'):53,('R','P'):31,('R','N'):14,('P','R'):1,('P','P'):6,('P','N'):3,('S','S'):12,('N','P'):1,('N','N'):33}
assert Counter(zip(first,second))==expect
# Independent swimmer detector: calibrate fixed plot end labels, mask by tolerances,
# estimate bar bands by 5-row periodic blank gutters, and use all band pixels.
q=np.asarray(Image.open('sw2.png').convert('RGB'),dtype=float)
color=[(235,193,200),(181,221,215),(207,235,248)]
locations=[y for y,p in enumerate(q[:,160]) if min(np.linalg.norm(p-np.array(c)) for c in color)<1]
runs=np.split(locations,np.flatnonzero(np.diff(locations)>1)+1)
assert len(runs)==110
indicators={}
for mon in (24,30):
 t=122.5+(927.5-122.5)*mon/36
 hit=0; border=0
 for rr in runs:
  p=q[rr]
  mr=np.linalg.norm(p-np.array([203,101,118]),axis=2)<.5
  bright=mr.sum(axis=0)>=max(1,len(rr)//2)
  ext=np.flatnonzero(bright)
  assert len(ext)>0
  edge=ext.max()
  if edge>t+3: hit+=1
  elif edge>=t-3: border+=1
 print('independent enrollment clock',mon,hit,border)
 indicators[mon]=(hit,border)
assert indicators=={24:(51,2),30:(16,3)}
