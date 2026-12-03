import hashlib
from pathlib import Path
import fitz
import math
import numpy as np
from PIL import Image
assert hashlib.sha256(Path('fit.pdf').read_bytes()).hexdigest()=='2c496c1c8fc82d4f7a0a23ea3e37a7fdfc9be53ce0529c75c4fd145f0a573604'
p=fitz.open('fit.pdf')[4]
a=p.get_drawings()
sx=203.131
y0=490.547
sy=12.8526
x0=331.532
def build(f):
 aa=[];bb=[]
 for k in f['items']:
  if k[0]=='l':
   aa.append(tuple(k[1]));bb.append(tuple(k[2]))
  elif k[0]=='c':
   p0,p1,p2,p3=map(np.asarray,k[1:])
   t=np.linspace(0.,1.,51)[:,None]
   z=((1-t)**3*p0+3*t*(1-t)**2*p1+3*t**2*(1-t)*p2+t**3*p3)
   aa.extend(z[:-1]);bb.extend(z[1:])
  else:raise RuntimeError(k)
 a,b=np.array(aa),np.array(bb)
 def take(mass):
  xx=x0+(mass-16.2)*sx
  ok=((a[:,0]<xx)&(b[:,0]>=xx))|((b[:,0]<xx)&(a[:,0]>=xx))
  if sum(ok)<2:raise RuntimeError((mass,xx,ok))
  ys=a[ok,1]+(xx-a[ok,0])/(b[ok,0]-a[ok,0])*(b[ok,1]-a[ok,1])
  return (y0-(max(ys)+min(ys))/2)/sy
 return take
blue,green=build(a[121]),build(a[133])
grid=np.arange(16.720,17.0401,.0005)
delta=np.array([green(m)-blue(m) for m in grid])
coef=np.polyfit(grid-16.9,delta,2)
fig=round(1/math.sqrt(coef[0]),6)
print("vector width",fig,"center",16.9-coef[1]/(2*coef[0]),"RMS",np.sqrt(np.mean((np.polyval(coef,grid-16.9)-delta)**2)))
print("text-only width",math.hypot(.02,.05),"text-plus-footnote width",math.sqrt(.02**2+.05**2+.025**2))
i=np.argmin([green(m) for m in grid]);a0=np.array([green(m) for m in grid]); ii=np.flatnonzero(a0-a0[i]<=1)
print("solid-green argmin and +1 support",grid[i],grid[ii[0]],grid[ii[-1]])
with open('mass_curves.csv','w') as f:
 f.write('mass_mev,nuclear_delta_chi2,combined_solid_delta_chi2\n')
 for m in np.arange(16.32,17.1341,.0005):
  v=f'{green(m):.7f}' if 16.72<=m<=17.04 else ''
  f.write(f'{m:.4f},{blue(m):.7f},{v}\n')
# Independent extraction from Poppler raster, not PyMuPDF geometry.
# Select a strip of the figure and identify saturated blue and green pixels.
page=np.array(Image.open('raster.png').convert('RGB'))
r=900/72
def takepx(m,co):
 col=round(r*(x0+(m-16.2)*sx))
 pix=page[round(358*r):round(492*r),col-2:col+3]
 rgb=np.array(co)
 y=np.where(np.linalg.norm(pix.astype(float)-rgb,axis=2)<=10)[0]
 assert len(y)>4,(m,co,len(y))
 return (y0-(np.median(y)+round(358*r)+.5)/r)/sy
for w in [.08,.10,.12]:
 bp=lambda m:takepx(m,[12,93,165])
 gp=lambda m:takepx(m,[0,185,69])
 dp=lambda m:gp(m)-bp(m)
 second=(dp(16.9+w)+dp(16.9-w)-2*dp(16.9))/2/w**2
 print('raster fixed offsets',w,'variance',1/second,'width',1/np.sqrt(second),'points',dp(16.9-w),dp(16.9),dp(16.9+w))
