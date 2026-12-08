"""Digitize the public Appendix Figure S2 two ways, without storing its image in the repo."""
import io, sys, subprocess
import fitz
import numpy as np
from PIL import Image
PDF=sys.argv[1]
doc=fitz.open(PDF); page=doc[16]
xref,alpha,*_=page.get_images(full=True)[0]
rect=page.get_image_rects(xref)[0]
a=np.array(Image.open(io.BytesIO(doc.extract_image(xref)['image'])).convert('RGB'))
m=np.array(Image.open(io.BytesIO(doc.extract_image(alpha)['image'])))>130
height,width=a.shape[:2]
def measure(rgb,mask,xf,yf):
 r,g,b=rgb.astype('int16').transpose(2,0,1)
 black=mask&(np.maximum(np.maximum(r,g),b)<90)
 red=mask&(r-g>60)&(r-b>60)
 blue=mask&(b-g>60)&(b-r>60)
 def ticks(lo,hi):
  sl=black[:,int(xf(330)):int(xf(347))]
  a,b=int(yf(lo)),int(yf(hi))
  strength=sl[a:b].sum(axis=1)
  ii=np.flatnonzero(strength>=.65*sl.shape[1])+a
  return np.mean(ii)
 t=[ticks(126,138),ticks(355,372),ticks(586,604)]
 assert abs(t[1]-(t[0]+t[2])/2)<2
 gain=(t[2]-t[0])/2
 x0,x1=int(xf(1750)),int(xf(1967))
 ans={}
 for tag,sel,lo,hi in [('placebo',black,510,562),('low',red,533,592),('high',blue,486,655)]:
  l,h=int(yf(lo)),int(yf(hi))
  rows,cols=np.where(sel[l:h,x0:x1])
  rows=rows+l;cols=cols+x0
  slope, off=np.polyfit(cols,rows,1)
  jj=np.abs(rows-(cols*slope+off))<3.8
  slope,off=np.polyfit(cols[jj],rows[jj],1)
  assert jj.sum()>100
  ans[tag]=(slope*xf(1985)+off-t[0])/gain
 return ans
native=measure(a,m,lambda x:x, lambda y:y)
# Use a separately rasterized copy of the full page.
bmp=subprocess.check_output(['pdftoppm','-f','17','-l','17','-scale-to','2500','-singlefile','-png',PDF])
res=np.array(Image.open(io.BytesIO(bmp)).convert('RGB'))
sx,sy=res.shape[1]/page.rect.width,res.shape[0]/page.rect.height
pop=measure(res,np.ones(res.shape[:2],bool),lambda x:sx*(rect.x0+rect.width*x/width),lambda y:sy*(rect.y0+rect.height*y/height))
published={'placebo':1.81,'low':1.85,'high':2.15}
for name,v in native.items():
 assert abs(v-pop[name])<.012
 print(f'{name}: embedded {v:.4f}, rendered {pop[name]:.4f}, published {published[name]:.2f}')
print('figure contrasts',*[round(native[n]-native['placebo'],4) for n in ('low','high')])
