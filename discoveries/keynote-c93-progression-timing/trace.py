"""Read the plotted curves of the corrected KEYNOTE-C93 supplement."""
import io
from pathlib import Path
import fitz
import numpy as np
from PIL import Image
doc=fitz.open(Path(__file__).with_name('mmc1.pdf'))
# x-axis left and right, y coordinates of 100 and 0 percent.
graphs={'iPFS':(33,257.5,1283.5,19.5,698.5),
        'PFS2':(34,257.5,1283.5,63.5,740.5)}
times=(0,3,6,9,12,18,24,30,36)
def load(which):
 page,x0,x1,y1,y0=graphs[which]
 imgs=doc[page].get_images(full=True)
 assert len(imgs)==1
 b=doc.extract_image(imgs[0][0])['image']
 return np.asarray(Image.open(io.BytesIO(b)).convert('RGB')).astype(int),x0,x1,y1,y0

def curve(which,arm,strict):
 img,x0,x1,y1,y0=load(which)
 out=[]
 for x in range(int(x0)+1,int(x0+(x1-x0)*36/54)+2):
  p=img[int(y1)-2:int(y0),x]
  r,g,b=p.T
  if arm==0:mask=(g-r>(65 if strict else 50))&(b-r>30)&(g!=b)
  else:mask=(r-g>40)&(b-g>20)&(r-b>10)
  if strict:
   if arm==0:mask&=(r<70)&(g<170)&(b<165)
   else:mask&=(g<90)&(r<170)&(b<140)
  else:
   mask&=(np.max(p,axis=1)<205)
  if which=='PFS2':
   ypix=np.arange(int(y1)-2,int(y0))
   mask &= ypix < (y0-(.64 if arm==0 else .49)*(y0-y1))
   for lx,hx,ly,hy in [(491,550,322,415),(724,792,375,470)]:
    if lx<=x<=hx:mask &= ~((ypix>=ly)&(ypix<=hy))
  inds=np.flatnonzero(mask)
  if len(inds):
   # Censor marks go upward; the curve is the lowest colored trace.
   yy=int(y1)-2+inds[-1]-(2.0 if strict else 2.5)
   out.append(((x-x0)/(x1-x0)*54, min(1.,max(0.,(y0-yy)/(y0-y1)))))
 assert len(out)>645,(which,arm,len(out))
 tx,ss=map(np.array,zip(*out))
 # If a censor mark merges into a vertical drop do not retain isolated
 # upward digitization noise. Averaging variants checks pixel sensitivity.
 level=np.interp(np.linspace(0.,36.,7201),tx,ss,left=1.)
 return np.minimum.accumulate(level)
for which in graphs:
 for st in (False,True):
  a,b=[curve(which,u,st) for u in (0,1)]
  d=a-b

  knots=[(round(float(a[int(t*200)]),4),round(float(b[int(t*200)]),4)) for t in times]
  print(which,st,'knots',dict(zip(times,knots)))
  def area(u,v):
    dx=d[int(u*200):int(v*200)+1]
    return float(np.trapezoid(dx,dx=.005))
  print(which,st,'areas',[(l,u,round(area(l,u),4)) for l,u in [(0,6),(0,12),(0,36),(6,36),(12,36)]])
